/**
 * @file GroupWeighting.cpp
 * @brief The plan of the second pass from the weights measured per group.
 */
#include "astdyn/orbit_determination/GroupWeighting.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

#include "GroupWeightingParts.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"

namespace astdyn::orbit_determination {

namespace {

using observations::OpticalObservation;
using namespace group_weighting;

/// The plan being filled, with the identifiers of its blocks and sectors.
struct PlanBuilder {
    GroupPlan plan;
    std::map<std::string, int> blocks;
    std::map<std::string, int> biases;
    std::map<std::string, int> used_groups;
};

/// The group an observation is weighted with: its year (or sector), else
/// its station; empty when both are too small.
std::string chosen_group(const ObservationKeys& keys,
                         const std::map<std::string, GroupWeights>& weights) {
    for (const auto* key : {&keys.year_group, &keys.station_group}) {
        const auto found = weights.find(*key);
        if (found != weights.end() &&
            found->second.count >= MIN_GROUP_OBSERVATIONS)
            return *key;
    }
    return {};
}

/// Index of @p key in @p ids, added when new.
int id_of(const std::string& key, std::map<std::string, int>& ids) {
    return ids.emplace(key, static_cast<int>(ids.size())).first->second;
}

void add_block(PlanBuilder& builder, size_t i, const GroupWeights& weights,
               const std::string& block_key) {
    const int block = id_of(block_key, builder.blocks);
    if (block == static_cast<int>(builder.plan.block_variances.size()))
        builder.plan.block_variances.push_back(weights.shared);
    builder.plan.blocks[i] = block;
}

void plan_observation(PlanBuilder& builder, size_t i,
                      const GroupWeights& weights,
                      const ObservationKeys& keys) {
    builder.plan.sigma_factors[i] = std::max(1.0, weights.sigma_factor);
    if (weights.is_biased)
        builder.plan.bias_groups[i] = id_of(keys.year_group, builder.biases);
    const bool has_shared_error =
        weights.shared.ra_rad2 > 0.0 || weights.shared.dec_rad2 > 0.0;
    if (has_shared_error) add_block(builder, i, weights, keys.block);
}

GroupReport report_of(const std::string& key, const GroupWeights& weights) {
    return {key, weights.count, weights.sigma_factor,
            std::sqrt(weights.shared.ra_rad2) * constants::RAD_TO_ARCSEC,
            std::sqrt(weights.shared.dec_rad2) * constants::RAD_TO_ARCSEC,
            weights.is_biased};
}

/// The groups in use, largest factor first.
std::vector<GroupReport> reports_of(
    const std::map<std::string, GroupWeights>& weights,
    const std::map<std::string, int>& used) {
    std::vector<GroupReport> reports;
    for (const auto& [key, count] : used)
        reports.push_back(report_of(key, weights.at(key)));
    std::sort(reports.begin(), reports.end(),
              [](const auto& a, const auto& b) {
                  return a.sigma_factor > b.sigma_factor;
              });
    return reports;
}

PlanBuilder empty_builder(size_t count) {
    PlanBuilder builder;
    builder.plan.sigma_factors.assign(count, 1.0);
    builder.plan.blocks.assign(count, -1);
    builder.plan.bias_groups.assign(count, -1);
    return builder;
}

// Gaia's correlated pairs are whitened row by row: a block across them
// would need the full covariance, so they keep their own.
GroupWeights weights_for(const OpticalObservation& obs,
                         const GroupWeights& group) {
    GroupWeights weights = group;
    if (obs.radec_covariance_arcsec2.has_value()) weights.shared = {};
    return weights;
}

void finish_plan(PlanBuilder& builder,
                 const std::map<std::string, GroupWeights>& weights) {
    auto& plan = builder.plan;
    plan.bias_group_count = static_cast<int>(builder.biases.size());
    plan.biased_sectors.resize(builder.biases.size());
    for (const auto& [sector, id] : builder.biases)
        plan.biased_sectors[id] = sector;
    plan.groups = reports_of(weights, builder.used_groups);
}

}  // namespace

GroupWeightingMode group_weighting_mode_named(const std::string& name) {
    static const std::map<std::string, GroupWeightingMode> modes{
        {"off", GroupWeightingMode::OFF},
        {"k", GroupWeightingMode::K},
        {"k_block", GroupWeightingMode::K_BLOCK},
        {"k_block_bias", GroupWeightingMode::K_BLOCK_BIAS}};
    const auto found = modes.find(name);
    if (found == modes.end())
        throw std::invalid_argument(
            "diffcorr.group_weighting: '" + name +
            "' sconosciuto (off, k, k_block, k_block_bias)");
    return found->second;
}

GroupPlan plan_group_weighting(GroupWeightingMode mode, const FirstFit& fit) {
    PlanBuilder builder = empty_builder(fit.observations.size());
    if (mode == GroupWeightingMode::OFF) return builder.plan;
    const auto keys = keys_of_all(fit.observations);
    const auto weights = measured_weights(accumulated(fit, keys), mode);
    for (size_t i = 0; i < keys.size(); ++i) {
        const std::string group = chosen_group(keys[i], weights);
        if (group.empty()) continue;
        plan_observation(builder, i,
                         weights_for(fit.observations[i], weights.at(group)),
                         keys[i]);
        ++builder.used_groups[group];
    }
    finish_plan(builder, weights);
    return builder.plan;
}

void apply_group_plan(const GroupPlan& plan,
                      std::vector<OpticalObservation>& obs,
                      DifferentialCorrectorSettings& settings) {
    for (size_t i = 0; i < obs.size(); ++i) {
        obs[i].sigma_ra = obs[i].sigma_ra * plan.sigma_factors[i];
        obs[i].sigma_dec = obs[i].sigma_dec * plan.sigma_factors[i];
        obs[i].correlation_block = plan.blocks[i];
        obs[i].bias_group = plan.bias_groups[i];
    }
    settings.block_variances = plan.block_variances;
    settings.bias_groups = plan.bias_group_count;
    settings.carpino_rejection = true;
}

}  // namespace astdyn::orbit_determination

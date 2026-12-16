/**
 * @file GroupMeasures.cpp
 * @brief Factor K, shared error b and bias of each group.
 */
#include <algorithm>
#include <cmath>

#include "GroupWeightingParts.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"

namespace astdyn::orbit_determination::group_weighting {

namespace {

BlockVariance shared_variance(const GroupSums& group) {
    if (group.pairs <= 0.0) return {};
    return {std::max(0.0, group.ra.pair_products / group.pairs),
            std::max(0.0, group.dec.pair_products / group.pairs)};
}

/// |mean| / (scatter / sqrt(n)) of one coordinate.
double mean_significance(const CoordinateSums& sums, int count) {
    if (count < 2) return 0.0;
    const double mean = sums.sum / count;
    const double variance = (sums.sum_sq - count * mean * mean) / (count - 1);
    if (variance <= 0.0) return 0.0;
    return std::abs(mean) / std::sqrt(variance / count);
}

bool has_bias(const GroupSums& group) {
    return mean_significance(group.ra, group.count) > BIAS_SIGNIFICANCE ||
           mean_significance(group.dec, group.count) > BIAS_SIGNIFICANCE;
}

/// Squared normalised residuals of a group less the shared part.
double unshared_chi(const GroupSums& group, const BlockVariance& shared) {
    return group.ra.chi - shared.ra_rad2 * group.ra.inverse_variance +
           group.dec.chi - shared.dec_rad2 * group.dec.inverse_variance;
}

/// K^2: the unshared chi over the equations of the group less its share of
/// the m fitted elements.
double sigma_factor(const GroupSums& group, const BlockVariance& shared,
                    int accepted) {
    const double equations = EQUATIONS_PER_OBSERVATION * group.count;
    const double all_equations =
        EQUATIONS_PER_OBSERVATION * static_cast<double>(accepted);
    const double free_fraction = 1.0 - STATE_SIZE / all_equations;
    const double chi = std::max(0.0, unshared_chi(group, shared));
    return std::sqrt(chi / (equations * free_fraction));
}

bool is_sector_group(const std::string& key) {
    return key.find("#S") != std::string::npos;
}

GroupWeights weights_of(const std::string& key, const GroupSums& group,
                        GroupWeightingMode mode, int accepted) {
    GroupWeights weights;
    weights.count = group.count;
    weights.is_biased = mode == GroupWeightingMode::K_BLOCK_BIAS &&
                        is_sector_group(key) && has_bias(group);
    if (mode != GroupWeightingMode::K && !weights.is_biased)
        weights.shared = shared_variance(group);
    weights.sigma_factor = sigma_factor(group, weights.shared, accepted);
    return weights;
}

}  // namespace

std::map<std::string, GroupWeights> measured_weights(const Accumulated& sums,
                                                     GroupWeightingMode mode) {
    std::map<std::string, GroupWeights> weights;
    for (const auto& [key, group] : sums.groups)
        weights[key] = weights_of(key, group, mode, sums.accepted);
    return weights;
}

}  // namespace astdyn::orbit_determination::group_weighting

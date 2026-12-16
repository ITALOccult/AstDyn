/**
 * @file GroupSums.cpp
 * @brief Sums of the residuals of a first fit by group and by block.
 */
#include <cmath>

#include "GroupWeightingParts.hpp"

namespace astdyn::orbit_determination::group_weighting {

namespace {

/// One residual against the sigmas the factors apply to [rad].
struct Measured {
    double ra_rad = 0.0;
    double dec_rad = 0.0;
    double sigma_ra_rad = 0.0;
    double sigma_dec_rad = 0.0;
};

// The RA residual is O-C times cos(dec): its sigma is projected the same way.
Measured measured(const observations::OpticalObservation& obs,
                  const ObservationResidual& residual) {
    return {residual.residual_ra.to_rad(), residual.residual_dec.to_rad(),
            obs.sigma_ra.to_rad() * std::cos(residual.computed_dec.to_rad()),
            obs.sigma_dec.to_rad()};
}

void add_coordinate(CoordinateSums& sums, double residual_rad,
                    double sigma_rad) {
    sums.chi += residual_rad * residual_rad / (sigma_rad * sigma_rad);
    sums.inverse_variance += 1.0 / (sigma_rad * sigma_rad);
    sums.sum += residual_rad;
    sums.sum_sq += residual_rad * residual_rad;
}

void add_to_group(GroupSums& group, const Measured& m) {
    ++group.count;
    add_coordinate(group.ra, m.ra_rad, m.sigma_ra_rad);
    add_coordinate(group.dec, m.dec_rad, m.sigma_dec_rad);
}

void add_to_block(BlockSums& block, const Measured& m,
                  const ObservationKeys& keys) {
    block.year_group = keys.year_group;
    block.station_group = keys.station_group;
    ++block.count;
    block.ra += m.ra_rad;
    block.dec += m.dec_rad;
    block.ra_sq += m.ra_rad * m.ra_rad;
    block.dec_sq += m.dec_rad * m.dec_rad;
}

/// Products r_i r_j over the pairs of different observations of a block:
/// (sum r)^2 - sum r^2.
void add_block_pairs(GroupSums& group, const BlockSums& block) {
    group.pairs += static_cast<double>(block.count) * (block.count - 1);
    group.ra.pair_products += block.ra * block.ra - block.ra_sq;
    group.dec.pair_products += block.dec * block.dec - block.dec_sq;
}

void add_measured(Accumulated& sums, const Measured& m,
                  const ObservationKeys& keys) {
    add_to_group(sums.groups[keys.year_group], m);
    add_to_group(sums.groups[keys.station_group], m);
    add_to_block(sums.blocks[keys.block], m, keys);
    ++sums.accepted;
}

}  // namespace

Accumulated accumulated(const FirstFit& fit,
                        const std::vector<ObservationKeys>& keys) {
    Accumulated sums;
    const auto match = matched_residuals(fit.observations, fit.residuals);
    for (size_t i = 0; i < keys.size(); ++i) {
        if (match[i] < 0 || fit.residuals[match[i]].outlier) continue;
        add_measured(sums,
                     measured(fit.observations[i], fit.residuals[match[i]]),
                     keys[i]);
    }
    for (const auto& [key, block] : sums.blocks) {
        add_block_pairs(sums.groups[block.year_group], block);
        add_block_pairs(sums.groups[block.station_group], block);
    }
    return sums;
}

}  // namespace astdyn::orbit_determination::group_weighting

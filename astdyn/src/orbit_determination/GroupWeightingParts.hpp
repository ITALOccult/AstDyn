/**
 * @file GroupWeightingParts.hpp
 * @brief Steps of the group weighting: keys of the observations, sums of
 *        the residuals by group and block, weights measured on them.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_PARTS_HPP
#define ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_PARTS_HPP

#include <map>
#include <string>
#include <vector>

#include "astdyn/orbit_determination/GroupWeighting.hpp"

namespace astdyn::orbit_determination::group_weighting {

/// The groups an observation can belong to, and its block.
struct ObservationKeys {
    std::string year_group;
    std::string station_group;
    std::string block;
};

/// Sums of one coordinate over a group [rad, rad^-2].
struct CoordinateSums {
    double chi = 0.0;
    double inverse_variance = 0.0;
    double sum = 0.0;
    double sum_sq = 0.0;
    double pair_products = 0.0;
};

/// Sums over a group of accepted residuals.
struct GroupSums {
    int count = 0;
    double pairs = 0.0;
    CoordinateSums ra;
    CoordinateSums dec;
};

/// Sums over one block (night or sector) [rad].
struct BlockSums {
    int count = 0;
    double ra = 0.0;
    double dec = 0.0;
    double ra_sq = 0.0;
    double dec_sq = 0.0;
    std::string year_group;
    std::string station_group;
};

/// Sums of the accepted residuals by group and by block.
struct Accumulated {
    std::map<std::string, GroupSums> groups;
    std::map<std::string, BlockSums> blocks;
    int accepted = 0;
};

/// The weights measured on one group.
struct GroupWeights {
    int count = 0;
    double sigma_factor = 1.0;
    BlockVariance shared;
    bool is_biased = false;
};

/// Keys of each observation; TESS ones by sector (SECTOR_GAP_DAYS).
std::vector<ObservationKeys> keys_of_all(
    const std::vector<observations::OpticalObservation>& obs);

/// The residual of each observation, by station and time (-1: none).
std::vector<int> matched_residuals(
    const std::vector<observations::OpticalObservation>& obs,
    const std::vector<ObservationResidual>& residuals);

/// Sums of the accepted residuals of the first fit.
Accumulated accumulated(const FirstFit& fit,
                        const std::vector<ObservationKeys>& keys);

/// K, b and bias of every group.
std::map<std::string, GroupWeights> measured_weights(const Accumulated& sums,
                                                     GroupWeightingMode mode);

}  // namespace astdyn::orbit_determination::group_weighting

#endif  // ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_PARTS_HPP

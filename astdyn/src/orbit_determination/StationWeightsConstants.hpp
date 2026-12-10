/**
 * @file StationWeightsConstants.hpp
 * @brief Statistics of the per-station weights (constants only).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_STATIONWEIGHTSCONSTANTS_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_STATIONWEIGHTSCONSTANTS_HPP

namespace astdyn::orbit_determination::station_weights {

/// Median of a chi-square distribution with one degree of freedom.
constexpr double CHI2_ONE_DOF_MEDIAN = 0.4549;

}  // namespace astdyn::orbit_determination::station_weights

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_STATIONWEIGHTSCONSTANTS_HPP

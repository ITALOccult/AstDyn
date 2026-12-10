/**
 * @file ResidualsConstants.hpp
 * @brief Light-time iteration and weighting limits of the residual
 *        calculator (constants only).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUALS_CONSTANTS_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUALS_CONSTANTS_HPP

namespace astdyn::orbit_determination::residuals_constants {

/// Light-time iteration: at most 5 passes, stop at 10 ns.
inline constexpr int LIGHT_TIME_MAX_ITERATIONS = 5;
inline constexpr double LIGHT_TIME_TOLERANCE_S = 1e-8;

/// Topocentric range floor [m] (safety against a zero distance).
inline constexpr double MIN_RANGE_M = 1.0;

/// Sigma used when an observation gives none (<= 0) [rad].
inline constexpr double MIN_SIGMA_RAD = 1e-10;

/// Floor of cos(dec) in the projected RA sigma (near the poles).
inline constexpr double MIN_COS_DEC = 1e-6;

}  // namespace astdyn::orbit_determination::residuals_constants

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUALS_CONSTANTS_HPP

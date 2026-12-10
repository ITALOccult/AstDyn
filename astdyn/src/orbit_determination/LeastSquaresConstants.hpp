/**
 * @file LeastSquaresConstants.hpp
 * @brief Limits of the least-squares orbit fitter (constants only).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_CONSTANTS_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_CONSTANTS_HPP

namespace astdyn::orbit_determination::least_squares {

/// Below this (squared) topocentric distance [m] the partials are zero.
inline constexpr double MIN_PARTIAL_DISTANCE = 1e-6;

/// No outlier rejection while the fit RMS is above 100": it lets the fitter
/// converge from a bad guess without losing data.
inline constexpr double MAX_RMS_FOR_REJECTION_ARCSEC = 100.0;

/// Floor of the rejection threshold [arcsec].
inline constexpr double MIN_REJECTION_THRESHOLD_ARCSEC = 0.1;

/// Halvings of the correction tried by the line search.
inline constexpr int LINE_SEARCH_STEPS = 8;

}  // namespace astdyn::orbit_determination::least_squares

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_CONSTANTS_HPP

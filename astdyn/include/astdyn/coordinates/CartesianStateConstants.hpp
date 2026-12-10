/**
 * @file CartesianStateConstants.hpp
 * @brief Tolerances of the Cartesian state (constants only).
 */
#ifndef ASTDYN_COORDINATES_CARTESIAN_STATE_CONSTANTS_HPP
#define ASTDYN_COORDINATES_CARTESIAN_STATE_CONSTANTS_HPP

namespace astdyn::coordinates::cartesian {

/// Specific energy below which the orbit is taken as parabolic (a = ∞).
inline constexpr double PARABOLIC_ENERGY = 1e-10;

/// Angular momentum below which the orbit is rectilinear (i = 0).
inline constexpr double RECTILINEAR_MOMENTUM = 1e-10;

/// Orbit regimes: |e - 1| and |energy| of a parabola, e of a circle,
/// inclination of an equatorial orbit.
inline constexpr double PARABOLIC_TOLERANCE = 1e-6;
inline constexpr double CIRCULAR_TOLERANCE = 1e-6;
inline constexpr double EQUATORIAL_TOLERANCE = 1e-6;

/// Relative tolerance of operator== on position and velocity, absolute
/// on mu.
inline constexpr double EQUALITY_TOLERANCE = 1e-10;

}  // namespace astdyn::coordinates::cartesian

#endif  // ASTDYN_COORDINATES_CARTESIAN_STATE_CONSTANTS_HPP

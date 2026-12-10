/**
 * @file KeplerianElementsConstants.hpp
 * @brief Tolerances and finite-difference steps of the Keplerian elements
 *        (constants only).
 */
#ifndef ASTDYN_COORDINATES_KEPLERIAN_ELEMENTS_CONSTANTS_HPP
#define ASTDYN_COORDINATES_KEPLERIAN_ELEMENTS_CONSTANTS_HPP

namespace astdyn::coordinates::keplerian {

/// Newton iteration of Kepler's equation.
inline constexpr double KEPLER_TOLERANCE = 1e-12;
inline constexpr int KEPLER_MAX_ITERATIONS = 50;

/// Orbit regimes.
inline constexpr double PARABOLIC_TOLERANCE = 1e-6;
inline constexpr double CIRCULAR_TOLERANCE = 1e-6;
inline constexpr double EQUATORIAL_TOLERANCE = 1e-6;

/// Cartesian -> elements: zero energy, node vector and eccentricity.
inline constexpr double PARABOLIC_ENERGY = 1e-10;
inline constexpr double DEGENERATE_VECTOR = 1e-10;

/// Finite-difference steps of the Jacobians (relative, then the floors).
inline constexpr double RELATIVE_STEP = 1e-8;
inline constexpr double MIN_SEMI_MAJOR_AXIS_STEP_KM = 1e-3;
inline constexpr double MIN_ECCENTRICITY_STEP = 1e-10;
inline constexpr double ANGLE_STEP_RAD = 1e-8;
inline constexpr double MIN_POSITION_STEP_KM = 1e-3;
inline constexpr double MIN_VELOCITY_STEP_KM_S = 1e-6;

}  // namespace astdyn::coordinates::keplerian

#endif  // ASTDYN_COORDINATES_KEPLERIAN_ELEMENTS_CONSTANTS_HPP

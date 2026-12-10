/**
 * @file CometaryElementsConstants.hpp
 * @brief Tolerances and iteration limits of the cometary elements
 *        (constants only).
 */
#ifndef ASTDYN_COORDINATES_COMETARY_ELEMENTS_CONSTANTS_HPP
#define ASTDYN_COORDINATES_COMETARY_ELEMENTS_CONSTANTS_HPP

namespace astdyn::coordinates::cometary {

/// |e - 1| below which the semi-major axis is taken as infinite.
inline constexpr double INFINITE_AXIS_TOLERANCE = 1e-10;

/// Orbit regimes.
inline constexpr double PARABOLIC_TOLERANCE = 1e-6;
inline constexpr double CIRCULAR_TOLERANCE = 1e-6;

/// |e - 1| below which the true anomaly comes from Barker's equation.
inline constexpr double BARKER_TOLERANCE = 1e-8;

/// Barker's parameter W = (3/2) Δt sqrt(μ / 2q³).
inline constexpr double BARKER_FACTOR = 1.5;

/// Newton iterations of Kepler's equation (elliptic and hyperbolic).
inline constexpr int KEPLER_MAX_ITERATIONS = 100;
inline constexpr double KEPLER_TOLERANCE = 1e-12;
inline constexpr double MIN_HYPERBOLIC_DERIVATIVE = 1e-15;

/// Starting guess H = sign(M) ln(2|M|/e + 1.8) for |M| >= 1.
inline constexpr double HYPERBOLIC_START_OFFSET = 1.8;

}  // namespace astdyn::coordinates::cometary

#endif  // ASTDYN_COORDINATES_COMETARY_ELEMENTS_CONSTANTS_HPP

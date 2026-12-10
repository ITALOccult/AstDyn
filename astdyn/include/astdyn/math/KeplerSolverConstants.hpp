/**
 * @file KeplerSolverConstants.hpp
 * @brief Defaults and starter coefficients of the Kepler equation solvers.
 */
#ifndef ASTDYN_MATH_KEPLER_SOLVER_CONSTANTS_HPP
#define ASTDYN_MATH_KEPLER_SOLVER_CONSTANTS_HPP

namespace astdyn::math {

/// Default convergence tolerance on the eccentric anomaly [rad].
inline constexpr double KEPLER_DEFAULT_TOLERANCE = 1e-12;

/// Default iteration limit.
inline constexpr int KEPLER_DEFAULT_MAX_ITERATIONS = 100;

/// Danby's starter E0 = M + 0.85 e sign(sin M).
inline constexpr double DANBY_STARTER_FACTOR = 0.85;

/// Steps of the bracketed solver: enough to bisect 2 pi below double
/// precision.
inline constexpr int KEPLER_MIN_BRACKET_STEPS = 200;

/// Hyperbolic starter H = sign(Mh) log(2|Mh|/e + 1.8).
inline constexpr double HYPERBOLIC_STARTER_OFFSET = 1.8;

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_KEPLER_SOLVER_CONSTANTS_HPP

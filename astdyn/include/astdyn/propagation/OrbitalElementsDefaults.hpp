/**
 * @file OrbitalElementsDefaults.hpp
 * @brief Defaults and coefficients of the orbital element conversions.
 */
#ifndef ASTDYN_PROPAGATION_ORBITAL_ELEMENTS_DEFAULTS_HPP
#define ASTDYN_PROPAGATION_ORBITAL_ELEMENTS_DEFAULTS_HPP

namespace astdyn::propagation {

/// |e - 1| below which an orbit counts as parabolic.
inline constexpr double PARABOLIC_ECCENTRICITY_TOLERANCE = 1e-8;

/// km^3 to m^3, for GM given in km^3/s^2.
inline constexpr double KM3_TO_M3 = 1e9;

/// Convergence tolerance of solve_kepler_equation [rad].
inline constexpr double KEPLER_EQUATION_TOLERANCE = 1e-12;

/// Iteration limit of solve_kepler_equation.
inline constexpr int KEPLER_EQUATION_MAX_ITERATIONS = 50;

/// Equatorial radius of the Sun used by the mean/osculating conversion [AU].
inline constexpr double MEAN_ELEMENTS_SUN_RADIUS_AU = 0.00465047;

/// Secular J2 rates: n * 3/4 * J2 * (R/p)^2 factor.
inline constexpr double J2_RATE_FACTOR = 0.75;

/// Secular J2 rates: coefficient of cos^2 i in the periapsis rate.
inline constexpr double J2_PERIAPSIS_COEFFICIENT = 5.0;

/// Secular J2 rates: coefficient of cos^2 i in the mean anomaly rate.
inline constexpr double J2_MEAN_ANOMALY_COEFFICIENT = 3.0;

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_ORBITAL_ELEMENTS_DEFAULTS_HPP

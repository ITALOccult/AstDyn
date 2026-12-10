/**
 * @file ConfiguratorDefaults.hpp
 * @brief Integrator parameters used by Configurator when the JSON
 *        configuration leaves them out (constants only).
 */
#ifndef ASTDYN_CORE_CONFIGURATOR_DEFAULTS_HPP
#define ASTDYN_CORE_CONFIGURATOR_DEFAULTS_HPP

namespace astdyn::core::configurator_defaults {

/// Initial step [days] and relative tolerance of every integrator.
inline constexpr double INITIAL_STEP_DAYS = 0.1;
inline constexpr double TOLERANCE = 1e-12;

/// Step limits [days] of RKF78, SABA4 and OrbFitDP.
inline constexpr double MIN_STEP_DAYS = 1e-6;
inline constexpr double MAX_STEP_DAYS = 100.0;
inline constexpr double ORBFIT_DP_MAX_STEP_DAYS = 5.0;

/// Radau: step limits [days] and Newton iterations per step.
inline constexpr double RADAU_MIN_STEP_DAYS = 1e-8;
inline constexpr int RADAU_NEWTON_ITERATIONS = 7;

/// AAS step parameter (smaller: shorter steps).
inline constexpr double AAS_PRECISION = 1e-4;

/// Gauss requested accuracy.
inline constexpr double GAUSS_ACCURACY = 1e-12;

}  // namespace astdyn::core::configurator_defaults

#endif  // ASTDYN_CORE_CONFIGURATOR_DEFAULTS_HPP

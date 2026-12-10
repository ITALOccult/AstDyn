/**
 * @file AASCoefficients.hpp
 * @brief Yoshida composition coefficients and step limits of the AAS
 *        integrator (constants only).
 */
#ifndef ASTDYN_PROPAGATION_AAS_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_AAS_COEFFICIENTS_HPP

#include "astdyn/core/Constants.hpp"

#include <cmath>

namespace astdyn::propagation::aas {

/// Orders of the composition: Yoshida 4 and its triple jump.
inline constexpr int ORDER_FOUR = 4;
inline constexpr int ORDER_SIX = 6;

/// Yoshida (1990) fourth-order triple jump: w1 = 1 / (2 - 2^(1/3)).
inline const double YOSHIDA_W1 = 1.0 / (2.0 - std::pow(2.0, 1.0 / 3.0));
inline const double YOSHIDA_W0 = 1.0 - 2.0 * YOSHIDA_W1;
/// Kick weights d_i and drift weights c_i.
inline const double KICK_D1 = YOSHIDA_W1;
inline const double KICK_D2 = YOSHIDA_W0;
inline const double DRIFT_C1 = YOSHIDA_W1 / 2.0;
inline const double DRIFT_C2 = (YOSHIDA_W1 + YOSHIDA_W0) / 2.0;
/// Sixth-order triple jump of the fourth-order scheme.
inline const double TRIPLE_JUMP_Z1 = 1.0 / (2.0 - std::pow(2.0, 1.0 / 5.0));
inline const double TRIPLE_JUMP_Z0 = 1.0 - 2.0 * TRIPLE_JUMP_Z1;

/// The kick uses the velocity at its midpoint.
inline constexpr double KICK_MIDPOINT = 0.5;

inline constexpr int MAX_INTEGRATION_STEPS = 20'000'000;
inline constexpr double MIN_STEP_SIZE_DAYS = 1e-8;
inline constexpr double MAX_STEP_SIZE_DAYS = 100.0;
inline constexpr double MIN_GRADIENT_FLOOR = 1e-20;
inline constexpr double MIN_RADIUS_AU = 1e-6;
/// Seed of the search for the smallest distance [AU].
inline constexpr double FAR_DISTANCE_AU = 1e20;
/// Spectral radius of the Keplerian Hessian 2 mu / r^3, and of its J2 term
/// 4 mu J2 Re^2 / r^5.
inline constexpr double KEPLER_GRADIENT_FACTOR = 2.0;
inline constexpr double J2_GRADIENT_FACTOR = 4.0;
inline constexpr double KEPLER_HESSIAN_FACTOR = 3.0;
inline constexpr double PERIHELION_RADIUS_AU = 2.0 * constants::R_SUN_AU;
/// Largest step closer than PERIHELION_RADIUS_AU: one minute [days].
inline constexpr double PERIHELION_MAX_STEP_DAYS =
    60.0 / constants::SECONDS_PER_DAY;
/// Largest step: the local Keplerian period divided by this.
inline constexpr double PERIOD_FRACTION_LIMIT = 20.0;
/// Fixed-point iterations of the time-symmetric step and their relative
/// convergence tolerance.
inline constexpr int SYMMETRIC_STEP_ITERATIONS = 6;
inline constexpr double SYMMETRIC_STEP_TOLERANCE = 1e-12;
inline constexpr double HALF = 0.5;

}  // namespace astdyn::propagation::aas

#endif  // ASTDYN_PROPAGATION_AAS_COEFFICIENTS_HPP

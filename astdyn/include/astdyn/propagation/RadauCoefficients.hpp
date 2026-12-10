/**
 * @file RadauCoefficients.hpp
 * @brief Radau IIA tableau, Newton iteration and step control of
 *        RadauIntegrator (constants only).
 */
#ifndef ASTDYN_PROPAGATION_RADAU_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_RADAU_COEFFICIENTS_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"

#include <cmath>
#include <limits>

namespace astdyn::propagation::radau {

/// Stages of the Radau IIA method (order 5).
inline constexpr int STAGES = IMPLICIT_RK_STAGES;

/// Radau points c_i.
inline const double C[STAGES] = {(4.0 - std::sqrt(6.0)) / 10.0,
                                 (4.0 + std::sqrt(6.0)) / 10.0, 1.0};

/// Runge-Kutta matrix a_ij.
inline const double A[STAGES][STAGES] = {
    {(88.0 - 7.0 * std::sqrt(6.0)) / 360.0,
     (296.0 - 169.0 * std::sqrt(6.0)) / 1800.0,
     (-2.0 + 3.0 * std::sqrt(6.0)) / 225.0},
    {(296.0 + 169.0 * std::sqrt(6.0)) / 1800.0,
     (88.0 + 7.0 * std::sqrt(6.0)) / 360.0,
     (-2.0 - 3.0 * std::sqrt(6.0)) / 225.0},
    {(16.0 - std::sqrt(6.0)) / 36.0, (16.0 + std::sqrt(6.0)) / 36.0,
     1.0 / 9.0}};

/// Weights b_i (stiffly accurate: the last row of A).
inline const double B[STAGES] = {(16.0 - std::sqrt(6.0)) / 36.0,
                                 (16.0 + std::sqrt(6.0)) / 36.0, 1.0 / 9.0};

/// The integration ends when the remaining time is below this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-14;
/// Step attempts after which integrate() and integrate_at() give up.
inline constexpr int MAX_STEP_ATTEMPTS = 5000000;
/// Consecutive rejected steps after which integrate() gives up.
inline constexpr int MAX_CONSECUTIVE_REJECTIONS = 1000;

/// Target time that never limits the next step.
inline constexpr double NO_TARGET = std::numeric_limits<double>::infinity();

/// Range the Newton iteration limit is clamped to by the constructor.
inline constexpr int MIN_NEWTON_ITERATIONS = 2;
inline constexpr int MAX_NEWTON_ITERATIONS = 10;
/// Newton sweeps allowed per solve, in units of the iteration limit.
inline constexpr int NEWTON_SWEEPS_PER_ITERATION = 3;
/// The Jacobian is recomputed every this many accepted steps.
inline constexpr int JACOBIAN_REFRESH_STEPS = 10;
/// Relative perturbation of the finite-difference Jacobian.
inline constexpr double JACOBIAN_PERTURBATION = 1e-8;
/// Correction at rounding level of the stage derivatives: converged.
inline constexpr double ROUNDING_TOLERANCE = 1e-15;
/// Floor of the scale of the Newton correction.
inline constexpr double CORRECTION_SCALE_FLOOR = 1e-300;
/// From this sweep on, a correction that shrinks by less than STALL_RATIO
/// stops the iteration; it is accepted if below STALLED_TOLERANCE.
inline constexpr int STALL_CHECK_SWEEP = 2;
inline constexpr double STALL_RATIO = 0.5;
inline constexpr double STALLED_TOLERANCE = 1e-12;

/// Step factor when the stage equations do not converge.
inline constexpr double NON_CONVERGED_STEP_FACTOR = 0.5;
/// Local error ~ h^6: two half steps carry 1/32 of it, so the difference
/// between the full and the two half steps is 31 times their error.
inline constexpr double RICHARDSON_DIVISOR = 31.0;
/// Error controller: safety factor, factor range, floor of the error,
/// exponent 1/(order + 1).
inline constexpr double STEP_SAFETY = 0.9;
inline constexpr double STEP_FACTOR_MIN = 0.2;
inline constexpr double STEP_FACTOR_MAX = 6.0;
inline constexpr double ERROR_FLOOR = 1e-20;
inline constexpr double ERROR_EXPONENT = 1.0 / 6.0;
/// A step within this factor of the minimum is accepted whatever its error.
inline constexpr double MIN_STEP_SLACK = 1.0000001;

}  // namespace astdyn::propagation::radau

#endif  // ASTDYN_PROPAGATION_RADAU_COEFFICIENTS_HPP

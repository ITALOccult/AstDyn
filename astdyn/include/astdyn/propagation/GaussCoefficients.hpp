/**
 * @file GaussCoefficients.hpp
 * @brief Gauss-Legendre tableau and step control of GaussIntegrator
 *        (constants only).
 */
#ifndef ASTDYN_PROPAGATION_GAUSS_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_GAUSS_COEFFICIENTS_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"

#include <cmath>

namespace astdyn::propagation::gauss {

/// Stages of the Gauss-Legendre method (order 6).
inline constexpr int STAGES = IMPLICIT_RK_STAGES;

/// Gauss points c_i.
inline const double C[STAGES] = {0.5 - std::sqrt(15.0) / 10.0, 0.5,
                                 0.5 + std::sqrt(15.0) / 10.0};

/// Runge-Kutta matrix a_ij.
inline const double A[STAGES][STAGES] = {
    {5.0 / 36.0, 2.0 / 9.0 - std::sqrt(15.0) / 15.0,
     5.0 / 36.0 - std::sqrt(15.0) / 30.0},
    {5.0 / 36.0 + std::sqrt(15.0) / 24.0, 2.0 / 9.0,
     5.0 / 36.0 - std::sqrt(15.0) / 24.0},
    {5.0 / 36.0 + std::sqrt(15.0) / 30.0, 2.0 / 9.0 + std::sqrt(15.0) / 15.0,
     5.0 / 36.0}};

/// Weights b_i.
inline const double B[STAGES] = {5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0};

/// The integration ends when the remaining time is below this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-14;
/// Picard iterations before a step is declared not converged.
inline constexpr int MAX_PICARD_ITERATIONS = 50;
/// After this many iterations a change above DIVERGENCE_CHANGE means
/// divergence.
inline constexpr int DIVERGENCE_CHECK_ITERATIONS = 10;
inline constexpr double DIVERGENCE_CHANGE = 100.0;
/// Floor of the scale of the relative change of a slope component.
inline constexpr double SLOPE_SCALE_FLOOR = 1.0e-12;

/// Fewer iterations than this grow the next step, more than
/// SLOW_CONVERGENCE_ITERATIONS shrink it.
inline constexpr int FAST_CONVERGENCE_ITERATIONS = 5;
inline constexpr int SLOW_CONVERGENCE_ITERATIONS = 15;
inline constexpr double STEP_GROWTH = 1.25;
inline constexpr double STEP_SHRINK = 0.8;
/// Factor applied to a step that did not converge.
inline constexpr double STEP_HALVING = 0.5;
/// Sundman-like scaling of the free step with r^1.5 (r in AU).
inline constexpr double SUNDMAN_EXPONENT = 1.5;
/// Steps after which integrate() gives up.
inline constexpr int MAX_STEPS = 1000000;

}  // namespace astdyn::propagation::gauss

#endif  // ASTDYN_PROPAGATION_GAUSS_COEFFICIENTS_HPP

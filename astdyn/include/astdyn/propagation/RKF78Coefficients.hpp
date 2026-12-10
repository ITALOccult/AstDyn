/**
 * @file RKF78Coefficients.hpp
 * @brief Fehlberg 7(8) tableau, step control and dense output of
 *        RKF78Integrator, and the classic RK4 weights (constants only).
 *
 * Reference: Fehlberg (1968) NASA TR R-287.
 */
#ifndef ASTDYN_PROPAGATION_RKF78_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_RKF78_COEFFICIENTS_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"

namespace astdyn::propagation::rk4 {

/// Fraction of the step at the two midpoint stages.
inline constexpr double HALF_STEP = 0.5;
/// The weights (1, 2, 2, 1) are divided by this.
inline constexpr double WEIGHT_DIVISOR = 6.0;
/// The integration ends when the remaining time is below this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-14;

}  // namespace astdyn::propagation::rk4

namespace astdyn::propagation::rkf78 {

/// Stages of the Fehlberg 7(8) pair.
inline constexpr int STAGES = RKF78_STAGES;

/// Nodes c_i.
inline constexpr double C[STAGES] = {
    0.0,       2.0 / 27.0, 1.0 / 9.0, 1.0 / 6.0, 5.0 / 12.0, 0.5, 5.0 / 6.0,
    1.0 / 6.0, 2.0 / 3.0,  1.0 / 3.0, 1.0,       0.0,        1.0};

/// Runge-Kutta matrix a_ij.
inline constexpr double A[STAGES][STAGES - 1] = {
    {},
    {2.0 / 27.0},
    {1.0 / 36.0, 1.0 / 12.0},
    {1.0 / 24.0, 0.0, 1.0 / 8.0},
    {5.0 / 12.0, 0.0, -25.0 / 16.0, 25.0 / 16.0},
    {1.0 / 20.0, 0.0, 0.0, 1.0 / 4.0, 1.0 / 5.0},
    {-25.0 / 108.0, 0.0, 0.0, 125.0 / 108.0, -65.0 / 27.0, 125.0 / 54.0},
    {31.0 / 300.0, 0.0, 0.0, 0.0, 61.0 / 225.0, -2.0 / 9.0, 13.0 / 900.0},
    {2.0, 0.0, 0.0, -53.0 / 6.0, 704.0 / 45.0, -107.0 / 9.0, 67.0 / 90.0, 3.0},
    {-91.0 / 108.0, 0.0, 0.0, 23.0 / 108.0, -976.0 / 135.0, 311.0 / 54.0,
     -19.0 / 60.0, 17.0 / 6.0, -1.0 / 12.0},
    {2383.0 / 4100.0, 0.0, 0.0, -341.0 / 164.0, 4496.0 / 1025.0, -301.0 / 82.0,
     2133.0 / 4100.0, 45.0 / 82.0, 45.0 / 164.0, 18.0 / 41.0},
    {3.0 / 205.0, 0.0, 0.0, 0.0, 0.0, -6.0 / 41.0, -3.0 / 205.0, -3.0 / 41.0,
     3.0 / 41.0, 6.0 / 41.0, 0.0},
    {-1777.0 / 4100.0, 0.0, 0.0, -341.0 / 164.0, 4496.0 / 1025.0, -289.0 / 82.0,
     2193.0 / 4100.0, 51.0 / 82.0, 33.0 / 164.0, 12.0 / 41.0, 0.0, 1.0}};

/// Weights of the 7th order solution.
inline constexpr double B7[STAGES] = {
    41.0 / 840.0, 0.0,        0.0,        0.0,         0.0,
    34.0 / 105.0, 9.0 / 35.0, 9.0 / 35.0, 9.0 / 280.0, 9.0 / 280.0,
    41.0 / 840.0, 0.0,        0.0};

/// Weights of the 8th order solution (the one propagated).
inline constexpr double B8[STAGES] = {
    0.0,          0.0,          0.0,         0.0,         0.0,
    34.0 / 105.0, 9.0 / 35.0,   9.0 / 35.0,  9.0 / 280.0, 9.0 / 280.0,
    0.0,          41.0 / 840.0, 41.0 / 840.0};

/// Safety factor of the new step size.
inline constexpr double STEP_SAFETY = 0.9;
/// Exponent of the step size update, 1 / (order + 1).
inline constexpr double STEP_EXPONENT = 0.125;
/// Floor of the error estimate when the step grows.
inline constexpr double MIN_ERROR = 1e-20;
/// The integration ends when the remaining time is below this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-14;
/// Steps (accepted or not) before the integration gives up.
inline constexpr int MAX_ITERATIONS = 1000000;
/// Consecutive rejected steps before the integration gives up.
inline constexpr int MAX_CONSECUTIVE_REJECTIONS = 1000;

/// Largest step during dense output [days]. Cubic Hermite interpolation
/// errs as O(h^4): natural steps of tens of days gave ~1500 km
/// (1.05 arcsec, measured); 2 days give ~60 m (4e-5 arcsec).
inline constexpr double DENSE_MAX_STEP_DAYS = 2.0;
/// A target this close outside a step still belongs to it [days].
inline constexpr double SEGMENT_MARGIN_DAYS = 1e-9;
/// Steps shorter than this are not interpolated [days].
inline constexpr double MIN_SEGMENT_SPAN_DAYS = 1e-300;
/// Coefficient 3 of the cubic Hermite basis polynomials.
inline constexpr double HERMITE_THREE = 3.0;

}  // namespace astdyn::propagation::rkf78

#endif  // ASTDYN_PROPAGATION_RKF78_COEFFICIENTS_HPP

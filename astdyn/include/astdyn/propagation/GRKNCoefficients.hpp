/**
 * @file GRKNCoefficients.hpp
 * @brief Butcher-Nystrom tableau RKN6(4)6FM (Dormand, El-Mikkawy, Prince 1987,
 * Table 5) (constants only).
 */
#ifndef ASTDYN_PROPAGATION_GRKN_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_GRKN_COEFFICIENTS_HPP

#include <array>

namespace astdyn::propagation::grkn {

/// Stages of RKN6(4)6FM.
inline constexpr int STAGES = 6;

inline constexpr std::array<double, STAGES> C = {
    {0.0, 1.0 / 10.0, 3.0 / 10.0, 7.0 / 10.0, 17.0 / 25.0, 1.0}};

inline constexpr std::array<double, STAGES> BHAT = {
    {151.0 / 2142.0, 5.0 / 116.0, 385.0 / 1368.0, 55.0 / 168.0,
     -6250.0 / 28101.0, 0.0}};

inline constexpr std::array<double, STAGES> BHATD = {
    {151.0 / 2142.0, 25.0 / 522.0, 275.0 / 684.0, 275.0 / 252.0,
     -78125.0 / 112404.0, 1.0 / 12.0}};

inline constexpr std::array<double, STAGES> B = {
    {1349.0 / 157500.0, 7873.0 / 50000.0, 192199.0 / 900000.0,
     521683.0 / 2100000.0, -16.0 / 125.0, 0.0}};

inline constexpr std::array<double, STAGES> BD = {
    {1349.0 / 157500.0, 7873.0 / 45000.0, 27457.0 / 90000.0,
     521683.0 / 630000.0, -2.0 / 5.0, 1.0 / 12.0}};

/// Runge-Kutta-Nystrom matrix a_ij of RKN6(4)6FM.
inline constexpr double A[STAGES][STAGES] = {
    {0, 0, 0, 0, 0, 0},
    {1.0 / 200.0, 0, 0, 0, 0, 0},
    {-1.0 / 2200.0, 1.0 / 22.0, 0, 0, 0, 0},
    {637.0 / 6600.0, -7.0 / 110.0, 7.0 / 33.0, 0, 0, 0},
    {225437.0 / 1968750.0, -30073.0 / 281250.0, 65569.0 / 281250.0,
     -9367.0 / 984375.0, 0, 0},
    {151.0 / 2142.0, 5.0 / 116.0, 385.0 / 1368.0, 55.0 / 168.0,
     -6250.0 / 28101.0, 0}};

/// First step when none is given [days].
inline constexpr double DEFAULT_INITIAL_STEP_DAYS = 1.0;
/// The integration ends when the remaining time is below this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-14;
/// Factor applied to a rejected or non-finite step.
inline constexpr double STEP_HALVING = 0.5;
/// Accepted steps after which the integration gives up.
inline constexpr int MAX_STEPS = 1000000;

/// PI step controller: safety factor, exponents 0.7/p and 0.4/p for the
/// embedded order p = 4, floor of the error, range of the step factor.
inline constexpr double CONTROLLER_SAFETY = 0.9;
inline constexpr double EMBEDDED_ORDER = 4.0;
inline constexpr double CONTROLLER_ALPHA = 0.7 / EMBEDDED_ORDER;
inline constexpr double CONTROLLER_BETA = 0.4 / EMBEDDED_ORDER;
inline constexpr double CONTROLLER_ERROR_FLOOR = 1e-18;
inline constexpr double STEP_FACTOR_MIN = 0.1;
inline constexpr double STEP_FACTOR_MAX = 5.0;

/// Coefficients of the Hessian of the Keplerian and J2 potentials.
inline constexpr double KEPLER_HESSIAN_FACTOR = 3.0;
inline constexpr double J2_HALF = 0.5;
inline constexpr double J2_DIAGONAL_Z2 = 15.0;
inline constexpr double J2_DIAGONAL = 3.0;
inline constexpr double J2_CROSS_Z = 30.0;
inline constexpr double J2_CROSS_Z2 = 105.0;
inline constexpr double J2_CROSS = 15.0;
inline constexpr double J2_POLAR = 6.0;
inline constexpr double J2_POLAR_Z = 5.0;

}  // namespace astdyn::propagation::grkn

#endif  // ASTDYN_PROPAGATION_GRKN_COEFFICIENTS_HPP

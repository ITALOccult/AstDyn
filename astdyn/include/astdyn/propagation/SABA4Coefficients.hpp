/**
 * @file SABA4Coefficients.hpp
 * @brief Splitting coefficients and step control of SABA4Integrator
 *        (constants only).
 *
 * Reference: Laskar & Robutel (2001), Celest. Mech. Dyn. Astron. 80, 39.
 */
#ifndef ASTDYN_PROPAGATION_SABA4_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_SABA4_COEFFICIENTS_HPP

#include <cmath>

namespace astdyn::propagation::saba4 {

inline const double SQRT30 = std::sqrt(30.0);

/// SABA4 drifts c1 c2 c3 c2 c1.
inline const double C1 = 0.5 - std::sqrt(525.0 + 70.0 * SQRT30) / 70.0;
inline const double C2 =
    (std::sqrt(525.0 + 70.0 * SQRT30) - std::sqrt(525.0 - 70.0 * SQRT30)) /
    70.0;
inline const double C3 = std::sqrt(525.0 - 70.0 * SQRT30) / 35.0;
inline const double SABA4_DRIFTS[] = {C1, C2, C3, C2, C1};

/// SABA4 kicks d1 d2 d2 d1.
inline const double D1 = 0.25 - SQRT30 / 72.0;
inline const double D2 = 0.25 + SQRT30 / 72.0;
inline const double SABA4_KICKS[] = {D1, D2, D2, D1};

/// SABA2 (error estimate): drifts c1 c2 c1, kicks 1/2 1/2.
inline const double S2_C1 = 0.5 - std::sqrt(3.0) / 6.0;
inline const double S2_C2 = std::sqrt(3.0) / 3.0;
inline const double SABA2_DRIFTS[] = {S2_C1, S2_C2, S2_C1};
inline const double SABA2_KICKS[] = {0.5, 0.5};

/// Accepted plus rejected steps before the integration gives up.
inline constexpr int MAX_STEPS = 5'000'000;
/// The integration ends when the remaining time is below this [days].
inline constexpr double END_TOLERANCE_DAYS = 1e-14;

/// Newton iterations and relative tolerance of the Kepler equation.
inline constexpr int KEPLER_MAX_ITERATIONS = 50;
inline constexpr double KEPLER_TOLERANCE = 1e-15;

/// Step control: safety factor, error floor, exponent (the SABA2 - SABA4
/// difference is O(eps h^4)) and limits of the step scale factor.
inline constexpr double STEP_SAFETY = 0.9;
inline constexpr double MIN_ERROR = 1e-30;
inline constexpr double STEP_EXPONENT = 0.25;
inline constexpr double MIN_STEP_SCALE = 0.2;
inline constexpr double MAX_STEP_SCALE = 5.0;

}  // namespace astdyn::propagation::saba4

#endif  // ASTDYN_PROPAGATION_SABA4_COEFFICIENTS_HPP

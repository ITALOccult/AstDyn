#ifndef ASTDYN_MATH_LAMBERT_CONSTANTS_HPP
#define ASTDYN_MATH_LAMBERT_CONSTANTS_HPP

// Universal-variable Lambert solver: Stumpff series and bisection on psi.
// Values only, no functions.

namespace astdyn::math::lambert {

// |z| below this uses the Stumpff series
constexpr double STUMPFF_SERIES_THRESHOLD = 1e-6;
// C(z) = 1/2 - z/24 + z^2/720, S(z) = 1/6 - z/120 + z^2/5040
constexpr double STUMPFF_C0 = 1.0 / 2.0;
constexpr double STUMPFF_C1 = 24.0;
constexpr double STUMPFF_C2 = 720.0;
constexpr double STUMPFF_S0 = 1.0 / 6.0;
constexpr double STUMPFF_S1 = 120.0;
constexpr double STUMPFF_S2 = 5040.0;

// psi bracket [-4 pi, 4 pi^2], lower bound raised by 0.1 while y < 0
constexpr double PSI_BOUND_FACTOR = 4.0;
constexpr double PSI_LOWER_STEP = 0.1;
constexpr int MAX_ITERATIONS = 100;
constexpr double TIME_TOLERANCE_DAY = 1e-12;

}  // namespace astdyn::math::lambert

#endif  // ASTDYN_MATH_LAMBERT_CONSTANTS_HPP

#pragma once
/// Fixed choices of the Gooding initial orbit determination and of its
/// universal-variable Kepler propagator.

#include <array>

#include "astdyn/core/Constants.hpp"

namespace astdyn::orbit_determination::gooding_iod {

/// to_eigen_si() is in metres and constants::AU in km: dividing by AU
/// alone left every vector 1000 times too large and dropped the slant
/// ranges.
inline constexpr double METERS_PER_AU = constants::AU * 1000.0;
/// Metres per AU, as written in the debug output.
inline constexpr double DEBUG_METERS_PER_AU = 1.495978707e11;

/// Below |z| = 1e-6 the Stumpff functions use their series.
inline constexpr double STUMPFF_SERIES_LIMIT = 1e-6;
/// Series C(z) = 1/2 - z/24 + z^2/720.
inline constexpr double STUMPFF_C0 = 0.5;
inline constexpr double STUMPFF_C1_DIVISOR = 24.0;
inline constexpr double STUMPFF_C2_DIVISOR = 720.0;
/// Series S(z) = 1/6 - z/120 + z^2/5040.
inline constexpr double STUMPFF_S0 = 1.0 / 6.0;
inline constexpr double STUMPFF_S1_DIVISOR = 120.0;
inline constexpr double STUMPFF_S2_DIVISOR = 5040.0;

/// |1/a| below this [1/AU] is treated as parabolic.
inline constexpr double PARABOLIC_ALPHA_LIMIT = 1e-9;
/// Floor of the logarithm argument of the hyperbolic first guess.
inline constexpr double MIN_LOG_ARGUMENT = 1e-300;
/// Newton iterations on the universal anomaly.
inline constexpr int KEPLER_MAX_ITERATIONS = 50;
inline constexpr double KEPLER_TOLERANCE = 1e-12;
/// Radii below this [AU] are a collision with the centre.
inline constexpr double MIN_RADIUS_AU = 1e-10;

/// Slant ranges below this [AU] have no direction.
inline constexpr double MIN_TOPOCENTRIC_RANGE_AU = 1e-8;
/// Finite-difference step of the slant ranges [AU].
inline constexpr double PERTURBATION_AU = 1e-4;
/// Below this the 2x2 Jacobian is singular.
inline constexpr double MIN_JACOBIAN_DETERMINANT = 1e-15;
/// A Newton step is at most this fraction of the larger range.
inline constexpr double MAX_STEP_FRACTION = 0.5;
/// Slant ranges are kept in [1e-4, 100] AU.
inline constexpr double MIN_RANGE_AU = 1e-4;
inline constexpr double MAX_RANGE_AU = 100.0;

/// Equal slant ranges [AU] tried, nearest to the caller's guess first,
/// when the Newton iteration from the guess does not converge: far from
/// the solution it wanders along a path that rounding changes, so the
/// same start converged on one platform and not on another.
inline constexpr std::array<double, 8> FALLBACK_RANGES_AU = {
    0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0};

}  // namespace astdyn::orbit_determination::gooding_iod

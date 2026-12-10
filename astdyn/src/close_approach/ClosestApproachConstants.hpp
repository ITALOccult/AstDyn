#pragma once
/// Fixed choices of the star-asteroid closest approach search.

namespace astdyn::close_approach::closest {

inline constexpr double AU_TO_KM = 1.495978707e8;
inline constexpr double ARCSEC_PER_DEG = 3600.0;
inline constexpr double DEGREES_PER_TURN = 360.0;
inline constexpr double MINUTES_PER_DAY = 24.0 * 60.0;

/// Below this |p x s| the separation is zero and its rate is -p'.s.
inline constexpr double MIN_CROSS_NORM = 1e-15;

/// Brent root search of d(theta)/dt.
inline constexpr int BRENT_MAX_ITERATIONS = 100;
inline constexpr double BRENT_EPSILON = 2.2e-16;
inline constexpr double BRENT_HALF = 0.5;
inline constexpr double BRENT_INTERPOLATION_LIMIT = 3.0;

/// At least three coarse samples per segment.
inline constexpr int MIN_COARSE_SAMPLES = 3;
/// Minima whose bracket ends are both beyond 3 x max_sep are skipped.
inline constexpr double PREFILTER_FACTOR = 3.0;
/// Offset that puts a probe inside the next segment [days].
inline constexpr double SEGMENT_PROBE_JD = 1e-9;
/// Approaches closer than one minute are the same one.
inline constexpr double DUPLICATE_WINDOW_JD = 1.0 / MINUTES_PER_DAY;

}  // namespace astdyn::close_approach::closest

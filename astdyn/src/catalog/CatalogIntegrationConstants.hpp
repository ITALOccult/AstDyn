#pragma once
/// Fixed choices of the catalogue integration (orbit queries and
/// Chebyshev fits).

#include <cstddef>

namespace astdyn::catalog::integration {

/// A Chebyshev fit of degree D uses D + 5 samples.
inline constexpr int FIT_EXTRA_SAMPLES = 5;
/// A segment of an orbit query needs at least two samples.
inline constexpr std::size_t MIN_SEGMENT_SAMPLES = 2;
/// Below 1 m the geocentric direction is undefined.
inline constexpr double MIN_GEOCENTRIC_DISTANCE_M = 1.0;
/// Finite-difference step of the provider velocity [s].
inline constexpr double VELOCITY_STEP_S = 60.0;
inline constexpr double METERS_PER_KM = 1000.0;
/// Star search along one segment: every ~7 minutes.
inline constexpr double SEGMENT_SEARCH_STEP_DAYS = 0.005;
/// RA samples are made continuous: a step over half a turn is a wrap.
inline constexpr double HALF_TURN_DEG = 180.0;
inline constexpr double FULL_TURN_DEG = 360.0;

}  // namespace astdyn::catalog::integration

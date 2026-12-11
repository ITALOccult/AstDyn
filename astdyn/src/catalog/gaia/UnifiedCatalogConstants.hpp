#pragma once
/// Fixed choices of UnifiedGaiaCatalog.

#include <cmath>
#include <cstddef>

namespace ioc::gaia::unified {

inline constexpr double DEG_TO_RAD = M_PI / 180.0;
inline constexpr double FULL_TURN_DEG = 360.0;

/// Corridor covering: cone radius >= 0.35 deg, scaled with the width. Small
/// cones are cheaper than wide ones: a query costs the square of its radius.
inline constexpr double MIN_CONE_RADIUS_DEG = 0.35;
inline constexpr double CONE_RADIUS_PER_WIDTH = 2.0;
/// Wider cones would make one star of a fast asteroid cost minutes of scan.
inline constexpr double MAX_CONE_RADIUS_DEG = 0.8;
/// Above the cone cap the radius grows by this factor, at most 8 times.
inline constexpr double CONE_RADIUS_GROWTH = 1.8;
inline constexpr int MAX_CONE_GROWTH_STEPS = 8;
inline constexpr std::size_t DEFAULT_MAX_CONES = 4000;
/// Interpolated cones every half radius along long segments.
inline constexpr double INTERPOLATION_STEP_PER_RADIUS = 0.5;

/// Segments shorter than this [rad] are treated as a point.
inline constexpr double ZERO_SEGMENT_RAD = 1e-10;
/// Default orbit sampling: this many steps over the window.
inline constexpr double DEFAULT_ORBIT_STEPS = 100.0;
/// Windows shorter than this [days] are point queries.
inline constexpr double POINT_WINDOW_DAYS = 1e-9;
/// End point closer than this [deg] to the last sample is not repeated.
inline constexpr double DUPLICATE_END_DEG = 1e-6;

/// Compressed V2 results are filtered on G only below this limit.
inline constexpr double COMPRESSED_FILTER_LIMIT_G = 21.0;

inline constexpr double FAINT_LIMIT_G = 21.0;
inline constexpr double COMPRESSED_LIMIT_G = 18.0;

/// Not measured: the backends do not report them.
inline constexpr double PLACEHOLDER_CACHE_HIT_RATE = 85.0;
inline constexpr std::size_t PLACEHOLDER_MEMORY_MB = 512;

inline constexpr int PROGRESS_START = 0;
inline constexpr int PROGRESS_DONE = 100;

}  // namespace ioc::gaia::unified

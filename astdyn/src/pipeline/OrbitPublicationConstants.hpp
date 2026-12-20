#pragma once
/// Units and sizes of the published .eq1 and of its changelog.

namespace astdyn::pipeline::orbit_publication {

inline constexpr double FULL_TURN_DEG = 360.0;
inline constexpr double HALF_TURN_DEG = 180.0;
inline constexpr double MM_PER_KM = 1.0e6;
inline constexpr double MAS_PER_DEG = 3.6e6;

/// Room for one formatted line of comment or changelog.
inline constexpr int LINE_BUFFER_SIZE = 192;

}  // namespace astdyn::pipeline::orbit_publication

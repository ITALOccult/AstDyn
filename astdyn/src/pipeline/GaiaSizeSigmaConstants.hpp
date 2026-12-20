#pragma once
/// Constants of the Gaia FPR size term.

namespace astdyn::pipeline::gaia_size {

/// Step of the geocentric distances along the orbit [day]: the distance
/// changes by well under 1% in it.
inline constexpr double DISTANCE_STEP_DAYS = 2.0;
inline constexpr double MAS_PER_RAD = 206264806.247;

}  // namespace astdyn::pipeline::gaia_size

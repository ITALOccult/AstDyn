#pragma once
/// Fixed values of the orbit refinement.

namespace astdyn::pipeline {

/// Times closer than this are the same observation: the MPC record and the
/// .rwo write the day with up to six decimals (0.09 s).
inline constexpr double SAME_OBSERVATION_DAYS = 1.0e-6;

}  // namespace astdyn::pipeline

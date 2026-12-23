#pragma once
#include "astdyn/GaiaFprMerge.hpp"
/// Fixed values of the orbit refinement.

namespace astdyn::pipeline {

/// Times closer than this are the same observation: the MPC record and the
/// .rwo write the day with up to six decimals (0.09 s).
inline constexpr double SAME_OBSERVATION_DAYS = gaia_fpr::SAME_OBSERVATION_DAYS;

/// Layout of the occultation residuals in the log.
inline constexpr double MAS_PER_ARCSEC = 1000.0;
inline constexpr int OCCULTATION_MJD_DIGITS = 5;
inline constexpr int DEFAULT_STREAM_DIGITS = 6;

}  // namespace astdyn::pipeline

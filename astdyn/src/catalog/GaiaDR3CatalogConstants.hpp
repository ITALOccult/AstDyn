#pragma once
/// Fixed choices of GaiaDR3Catalog and Star::predict_at.

namespace astdyn::catalog::gaia_dr3 {

/// Stars without a measured parallax are placed at 1 kpc.
inline constexpr double DEFAULT_DISTANCE_PC = 1000.0;
inline constexpr double MAS_PER_ARCSEC = 1000.0;

/// Error and photometry cache, under $HOME (or the working directory).
inline constexpr const char* CACHE_FILE_NAME = "star_errors_cache.db";
inline constexpr const char* CACHE_DIRECTORY = "/.ioccultcalc/";

}  // namespace astdyn::catalog::gaia_dr3

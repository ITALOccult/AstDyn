#pragma once
/// Fixed choices of GaiaDR3Catalog and Star::predict_at.

namespace astdyn::catalog::gaia_dr3 {

/// Stars without a measured parallax are placed at 1 kpc.
inline constexpr double DEFAULT_DISTANCE_PC = 1000.0;
inline constexpr double MAS_PER_ARCSEC = 1000.0;

/// Error and photometry cache, under $HOME (or the working directory).
inline constexpr const char* CACHE_FILE_NAME = "star_errors_cache.db";
inline constexpr const char* CACHE_DIRECTORY = "/.ioccultcalc/";

/// Star data are asked twice at most, and not waited for long: a search
/// ends without them, and says so.
inline constexpr int ARCHIVE_TIMEOUT_SECONDS = 15;
inline constexpr int ARCHIVE_RETRIES = 1;
/// The two tries need no spacing beyond the pause before a retry.
inline constexpr int NO_RATE_LIMIT = 0;
/// After a failure the archive is not asked for this long.
inline constexpr int ARCHIVE_REST_SECONDS = 120;
/// Another TAP server (a mirror, or the one of the tests).
inline constexpr const char* ARCHIVE_URL_VARIABLE = "ASTDYN_GAIA_TAP_URL";

}  // namespace astdyn::catalog::gaia_dr3

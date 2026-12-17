/**
 * @file GaiaFprArchive.hpp
 * @brief Gaia FPR astrometry of a numbered asteroid, downloaded once from the
 *        Gaia archive and kept in a local cache.
 *
 * Neither the MPC nor AstDyS distribute the observations of
 * gaiafpr.sso_observation, and JPL uses them: on 8 Occult4 events the median
 * cross-track error of our prediction went from 19.1 km without them to
 * 1.0 km with them. The FPR is a closed release, so a cached file never
 * needs refreshing; an asteroid without FPR observations is cached as a
 * header-only CSV, so that it is not asked for again.
 */
#ifndef ASTDYN_IO_GAIA_FPR_ARCHIVE_HPP
#define ASTDYN_IO_GAIA_FPR_ARCHIVE_HPP

#include <optional>
#include <string>

namespace astdyn::io::gaia_fpr {

/// Where the cache is unless diffcorr.gaia_fpr_cache says otherwise.
inline constexpr const char* DEFAULT_CACHE_DIR = "~/.ioccultcalc/gaia_fpr";

/// <cache_dir>/<number>_gaia_fpr.csv, with ~ expanded.
[[nodiscard]] std::string cache_file(int asteroid_number,
                                     const std::string& cache_dir);

/**
 * @brief The cached CSV of @p asteroid_number, downloaded first when it is
 *        not in the cache.
 * @return nullopt when it is not cached and cannot be downloaded: off-line
 *         mode or archive unreachable. The fit then goes on without Gaia,
 *         and the caller says so.
 */
[[nodiscard]] std::optional<std::string> cached_csv(
    int asteroid_number, const std::string& cache_dir);

}  // namespace astdyn::io::gaia_fpr

#endif  // ASTDYN_IO_GAIA_FPR_ARCHIVE_HPP

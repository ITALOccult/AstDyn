#pragma once
/**
 * @file GaiaFprMerge.hpp
 * @brief The Gaia FPR astrometry added to the observations of a fit: the one
 *        place where it is found, read and merged, for AstDynEngine and for
 *        pipeline::fit_observations alike.
 *
 * Neither the MPC nor AstDyS distribute it, and JPL uses it. The file is
 * <stem>_gaia_fpr.csv beside the observation file first; with
 * GaiaFprSource::ARCHIVE then the cache of config.fit_gaia_fpr_cache_dir,
 * filled from the Gaia archive when missing (numbered asteroids only). Off
 * line and not cached, the fit goes on without Gaia and says so. The
 * download is the provider's: the merge itself never touches the network.
 */

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace astdyn::gaia_fpr {

/// Times closer than this are the same observation: the MPC record and the
/// .rwo write the day with up to six decimals (0.09 s).
inline constexpr double SAME_OBSERVATION_DAYS = 1.0e-6;

/// The cached CSV of an asteroid (number, cache folder), fetched when not
/// cached; nullopt when it cannot be had.
using Provider = std::function<std::optional<std::string>(
    int asteroid_number, const std::string& cache_dir)>;

/// The Gaia archive behind the local cache (io::gaia_fpr::cached_csv).
[[nodiscard]] Provider archive_provider();

/// The Gaia FPR file of the fit of @p observation_file; empty when there is
/// none or config.fit_gaia_fpr is OFF.
[[nodiscard]] std::string file_for(const std::string& observation_file,
                                   const AstDynConfig& config,
                                   const Provider& provider);

/**
 * @brief Drops from @p all the Gaia records (code 258) at the epoch of one
 *        of @p gaia: the FPR ones carry the full RA/Dec covariance.
 * @return how many were dropped.
 */
std::size_t drop_duplicates(
    const std::vector<observations::OpticalObservation>& gaia,
    std::vector<observations::OpticalObservation>& all);

/// What merge() did.
struct MergeResult {
    std::string file;
    std::size_t added_count = 0;
    std::size_t replaced_count = 0;
    /// The archive's Gaia FPR was wanted and could not be had.
    bool is_missing = false;
};

/// The archive's Gaia FPR is wanted, missing, and config says it is
/// required (diffcorr.gaia_fpr_required): the fit must not go on.
class MissingGaiaFprError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

/// Adds to @p all the Gaia FPR observations of @p observation_file, in
/// place of the same Gaia transits already there.
/// @throws MissingGaiaFprError when it is missing and required.
MergeResult merge(const std::string& observation_file,
                  const AstDynConfig& config,
                  std::vector<observations::OpticalObservation>& all,
                  const Provider& provider = archive_provider());

}  // namespace astdyn::gaia_fpr

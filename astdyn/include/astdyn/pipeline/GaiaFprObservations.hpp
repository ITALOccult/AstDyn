#pragma once
/**
 * @file GaiaFprObservations.hpp
 * @brief The Gaia FPR astrometry of a fit: where it comes from, and the
 *        Gaia records it replaces.
 */

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/observations/Observation.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace astdyn::pipeline {

/**
 * @brief The Gaia FPR file of the fit of @p rwo_file.
 *
 * <stem>_gaia_fpr.csv beside the .rwo first; with GaiaFprSource::ARCHIVE then
 * the cache of config.fit_gaia_fpr_cache_dir, downloaded into from the Gaia
 * archive when missing (numbered asteroids only). Off line and not cached,
 * the fit goes on without Gaia and says so.
 * @return empty when there is none (or diffcorr.gaia_fpr is off).
 */
[[nodiscard]] std::string fit_gaia_fpr_file(const std::string& rwo_file,
                                            const AstDynConfig& config);

/**
 * @brief Drops from @p all the Gaia records (code 258) at the epoch of one
 *        of @p gaia: the FPR ones carry the full RA/Dec covariance.
 * @return how many were dropped.
 */
std::size_t drop_gaia_fpr_duplicates(
    const std::vector<observations::OpticalObservation>& gaia,
    std::vector<observations::OpticalObservation>& all);

}  // namespace astdyn::pipeline

/**
 * @file GaiaFprObservations.cpp
 * @brief The Gaia FPR astrometry of a fit, as the pipeline names it: the
 *        work is gaia_fpr's (GaiaFprMerge), shared with AstDynEngine.
 */
#include "astdyn/pipeline/GaiaFprObservations.hpp"

#include "astdyn/GaiaFprMerge.hpp"

namespace astdyn::pipeline {

std::string fit_gaia_fpr_file(const std::string& rwo_file,
                              const AstDynConfig& config) {
    return gaia_fpr::file_for(rwo_file, config, gaia_fpr::archive_provider());
}

std::size_t drop_gaia_fpr_duplicates(
    const std::vector<observations::OpticalObservation>& gaia,
    std::vector<observations::OpticalObservation>& all) {
    return gaia_fpr::drop_duplicates(gaia, all);
}

}  // namespace astdyn::pipeline

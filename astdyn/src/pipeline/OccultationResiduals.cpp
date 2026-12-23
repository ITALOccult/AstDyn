/**
 * @file OccultationResiduals.cpp
 * @brief O - C of the occultations used by a fit, in the log.
 */
#include "OccultationResiduals.hpp"

#include <iomanip>
#include <iostream>

#include "OrbitRefinementConstants.hpp"
#include "astdyn/observations/Occult4Astrometry.hpp"

namespace astdyn::pipeline {

void report_occultation_residuals(AstDynEngine& fitter) {
    for (const auto& r : fitter.orbit_residuals()) {
        if (r.observatory_code != observations::OCCULTATION_STATION) continue;
        std::cout << "[occultazione] MJD " << std::fixed
                  << std::setprecision(OCCULTATION_MJD_DIGITS) << r.time.mjd()
                  << " O-C RA " << r.residual_ra.to_arcsec() * MAS_PER_ARCSEC
                  << " Dec " << r.residual_dec.to_arcsec() * MAS_PER_ARCSEC
                  << " mas, chi2 " << r.chi_squared << std::defaultfloat
                  << std::setprecision(DEFAULT_STREAM_DIGITS) << "\n";
    }
}

}  // namespace astdyn::pipeline

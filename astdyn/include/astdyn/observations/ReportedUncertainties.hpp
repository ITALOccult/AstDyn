/**
 * @file ReportedUncertainties.hpp
 * @brief Astrometric uncertainties that observers report in ADES, matched to
 *        the 80-column records of the same observations.
 */
#ifndef ASTDYN_OBSERVATIONS_REPORTED_UNCERTAINTIES_HPP
#define ASTDYN_OBSERVATIONS_REPORTED_UNCERTAINTIES_HPP

#include "astdyn/observations/Observation.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace astdyn::observations {

/// An ADES record and the time of a 80-column record of the same observation
/// differ by the rounding of the 80-column date (1e-6 day at best, 1e-5 day
/// for many stations): wider than that, and narrower than two exposures.
inline constexpr double REPORTED_UNCERTAINTY_MATCH_DAYS = 2.0e-5;

/// Reported sigmas below this are raised to it: surveys quote down to 0.05",
/// which leaves out the errors shared by a night and by a catalogue zone, and
/// such weights made the ellipse too narrow (42% of 24 OWC events within 1
/// sigma of JPL's track).
inline constexpr double REPORTED_UNCERTAINTY_FLOOR_ARCSEC = 0.2;

/// What an observer reported for one observation (ADES rmsRA, rmsDec).
struct ReportedUncertainty {
    double mjd_utc = 0.0;
    std::string station;
    double rms_ra_arcsec = 0.0;  ///< of alpha*cos(delta)
    double rms_dec_arcsec = 0.0;
};

/// Their file next to the observations: "obs/9091.mpc" -> "obs/9091.rms".
std::string reported_uncertainties_path(const std::string& observations_path);

/// One line each: "<MJD UTC> <station> <rmsRA> <rmsDec>", arcseconds.
std::string format_reported_uncertainties(
    const std::vector<ReportedUncertainty>& uncertainties);

/// The lines format_reported_uncertainties() writes; unreadable lines are
/// skipped. A missing file gives none.
std::vector<ReportedUncertainty> read_reported_uncertainties(
    const std::string& path);

/**
 * @brief Gives each observation the sigmas reported for it: same station, the
 *        nearest time within REPORTED_UNCERTAINTY_MATCH_DAYS.
 *
 * Sigmas below REPORTED_UNCERTAINTY_FLOOR_ARCSEC are raised to it.
 * Observations without a report keep their sigmas (0.5" for the MPC records),
 * and so do those with their own (RA, Dec) covariance.
 * @return number of observations whose sigmas were replaced
 */
std::size_t apply_reported_uncertainties(
    std::vector<OpticalObservation>& observations,
    const std::vector<ReportedUncertainty>& uncertainties);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_REPORTED_UNCERTAINTIES_HPP

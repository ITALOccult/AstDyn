/**
 * @file Occult4Astrometry.hpp
 * @brief Asteroid positions measured by stellar occultations, from the
 *        Asteroid~Observations.xml file of Occult4.
 */
#ifndef ASTDYN_OBSERVATIONS_OCCULT4_ASTROMETRY_HPP
#define ASTDYN_OBSERVATIONS_OCCULT4_ASTROMETRY_HPP

#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/// MPC code of a geocentric occultation observation.
inline constexpr const char* OCCULTATION_STATION = "244";

/// Which occultations of the file are read.
struct Occult4Selection {
    std::string asteroid;          ///< number, as in <Asteroid>
    double before_mjd_utc = 0.0;   ///< only earlier events; 0: all
    double min_sigma_mas = 1.0;    ///< floor of each sigma
};

/**
 * @brief One observation per occultation of @c selection.asteroid: the
 *        geocentric position of the asteroid's centre at <ReferenceTime>,
 *        as JPL takes it from Occult4.
 *
 * Position: the star's (RA, Dec of <Star>: ICRS at the date, with proper
 * motion and parallax) plus the offsets dRACosDec and dDec of <MainBody>.
 * Sigmas: UncertRA, UncertDec of <MainBody> (which include the timing) and
 * the star's own, in quadrature, never below @c min_sigma_mas. Events
 * without astrometry (quality 5 and 6 of <EllipticFit>, no chord, or an
 * unseen primary) are skipped. The sigmas also go into
 * radec_covariance_arcsec2, so that no station or night weighting of the
 * fit touches them, as for Gaia.
 */
[[nodiscard]] std::vector<OpticalObservation> read_occult4_astrometry(
    const std::string& path, const Occult4Selection& selection);

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_OCCULT4_ASTROMETRY_HPP

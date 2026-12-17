/**
 * @file GaiaSSOConstants.hpp
 * @brief Units and epochs of the Gaia sso_observation table.
 */
#ifndef ASTDYN_OBSERVATIONS_GAIA_SSO_CONSTANTS_HPP
#define ASTDYN_OBSERVATIONS_GAIA_SSO_CONSTANTS_HPP

namespace astdyn::observations {

/// epoch_utc counts days from J2010.0 UTC, 2010-01-01T00:00.
inline constexpr double JD_J2010_UTC = 2455197.5;

/// Observatory code of the Gaia astrometry: its sigmas (mas level) and RA/Dec
/// correlations are its own, kept by the Veres 2017 weights and, by default,
/// out of the Carpino rejection.
inline constexpr const char* GAIA_FPR_STATION = "258";

/// The error columns are in mas.
inline constexpr double MAS_TO_ARCSEC = 1.0e-3;

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_GAIA_SSO_CONSTANTS_HPP

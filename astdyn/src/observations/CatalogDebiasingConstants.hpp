/**
 * @file CatalogDebiasingConstants.hpp
 * @brief Layout of the bias.dat table of Eggl et al. (2020).
 */
#ifndef ASTDYN_OBSERVATIONS_CATALOG_DEBIASING_CONSTANTS_HPP
#define ASTDYN_OBSERVATIONS_CATALOG_DEBIASING_CONSTANTS_HPP

namespace astdyn::observations::debiasing {

/// RA, Dec offsets [arcsec] and their proper motions [mas/yr].
inline constexpr int VALUES_PER_CATALOG = 4;
inline constexpr int RA_OFFSET = 0;
inline constexpr int DEC_OFFSET = 1;
inline constexpr int RA_DRIFT = 2;
inline constexpr int DEC_DRIFT = 3;
inline constexpr double MAS_PER_ARCSEC = 1000.0;
/// Header lines: the resolution, and the line after which the letters of
/// the catalogues follow.
inline constexpr const char* NSIDE_TAG = "! NSIDE=";
inline constexpr const char* CATALOGS_TAG = "! Catalogs in this file";

}  // namespace astdyn::observations::debiasing

#endif  // ASTDYN_OBSERVATIONS_CATALOG_DEBIASING_CONSTANTS_HPP

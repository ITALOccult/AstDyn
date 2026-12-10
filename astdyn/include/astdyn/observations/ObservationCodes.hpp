/**
 * @file ObservationCodes.hpp
 * @brief Catalogue codes and default uncertainties of the observations.
 */
#ifndef ASTDYN_OBSERVATIONS_OBSERVATION_CODES_HPP
#define ASTDYN_OBSERVATIONS_OBSERVATION_CODES_HPP

namespace astdyn::observations {

/**
 * @brief Observation catalog code
 */
enum class CatalogCode {
    UNKNOWN = 0,
    USNO_A2 = 1,
    USNO_B1 = 2,
    UCAC1 = 3,
    UCAC2 = 4,
    UCAC3 = 5,
    UCAC4 = 6,
    USNO_SA2 = 7,
    TYCHO_1 = 8,
    TYCHO_2 = 9,
    GAIA_DR1 = 10,
    GAIA_DR2 = 11,
    GAIA_DR3 = 12,
    GSC_1_2 = 13,
    GSC_2_3 = 14,
    CMC_14 = 15,
    CMC_15 = 16,
    PPMXL = 17
};

/// Default RA and Dec uncertainty of an optical observation [arcsec].
inline constexpr double DEFAULT_SIGMA_ARCSEC = 0.5;

/// Default uncertainty of a photometric observation [mag].
inline constexpr double DEFAULT_SIGMA_MAGNITUDE = 0.1;

/// Default timing uncertainty of an occultation observation [s].
inline constexpr double DEFAULT_SIGMA_TIMING_S = 0.001;

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_OBSERVATION_CODES_HPP

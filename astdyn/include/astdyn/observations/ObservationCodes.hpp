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
    PPMXL = 17,
    TWO_MASS = 18,
    AC = 19,
    ACRS = 20,
    ACT = 21,
    AG = 22,
    AGK3 = 23,
    AKARI = 24,
    APASS = 25,
    ATLAS_REFCAT2 = 26,
    COSMOS = 27,
    FK4 = 28,
    GAIA_2016 = 29,
    GAIA_EDR3 = 30,
    GAIA_INT = 31,
    GSC = 32,
    GSC_1_0 = 33,
    GSC_1_1 = 34,
    GSC_2_2 = 35,
    GSC_ACT = 36,
    GZ = 37,
    HIPPARCOS_1 = 38,
    HIPPARCOS_2 = 39,
    IDA93 = 40,
    IHW = 41,
    IRASPSC = 42,
    LICK_GASPRA = 43,
    LSST2502 = 44,
    MPOSC3 = 45,
    NOMAD = 46,
    PERTH_70 = 47,
    PPM = 48,
    PS1_DR1 = 49,
    PS1_DR2 = 50,
    SAO = 51,
    SAO1984 = 52,
    SDSS_DR16 = 53,
    SDSS_DR7 = 54,
    SDSS_DR8 = 55,
    SDSS_DR9 = 56,
    SST_RC1 = 57,
    SST_RC4 = 58,
    USNO_UBAD = 59,
    USNO_UBSC = 60,
    UCAC5 = 61,
    URAT1 = 62,
    URAT2 = 63,
    USNO_A1 = 64,
    USNO_B2 = 65,
    USNO_SA1 = 66,
    WISE = 67,
    YALE = 68,
    ZZCAT = 69
};

/// Default RA and Dec uncertainty of an optical observation [arcsec].
inline constexpr double DEFAULT_SIGMA_ARCSEC = 0.5;

/// Default uncertainty of a photometric observation [mag].
inline constexpr double DEFAULT_SIGMA_MAGNITUDE = 0.1;

/// Default timing uncertainty of an occultation observation [s].
inline constexpr double DEFAULT_SIGMA_TIMING_S = 0.001;

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_OBSERVATION_CODES_HPP

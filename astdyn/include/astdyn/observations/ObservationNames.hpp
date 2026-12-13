/**
 * @file ObservationNames.hpp
 * @brief MPC catalogue letters and display names of catalogues and
 * observation types.
 */
#ifndef ASTDYN_OBSERVATIONS_OBSERVATION_NAMES_HPP
#define ASTDYN_OBSERVATIONS_OBSERVATION_NAMES_HPP

#include <array>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations {

/// A star catalogue: MPC one-letter code and display name.
struct CatalogName {
    char mpc_code;
    CatalogCode catalog;
    const char* name;
};

/// Column 72 of the 80-column record, as the MPC publishes it (POST
/// data.minorplanetcenter.net/api/catalog-codes, 2026-12-13); every other code
/// means UNKNOWN.
inline constexpr std::array<CatalogName, 69> CATALOG_NAMES{{
    {'L', CatalogCode::TWO_MASS, "2MASS"},
    {'A', CatalogCode::AC, "Astrographic Catalogue"},
    {'F', CatalogCode::ACRS, "ACRS"},
    {'l', CatalogCode::ACT, "ACT"},
    {'@', CatalogCode::AG, "Astronomische Gesellschaft 1"},
    {'D', CatalogCode::AGK3, "AGK 3"},
    {'!', CatalogCode::AKARI, "AKARI Point Source Catalogs"},
    {'8', CatalogCode::APASS, "AAVSO Photometric All-Sky Survey"},
    {'Z', CatalogCode::ATLAS_REFCAT2, "ATLAS-REFCAT 2"},
    {'w', CatalogCode::CMC_14, "CMC 14"},
    {'Q', CatalogCode::CMC_15, "CMC 15"},
    {'J', CatalogCode::COSMOS, "COSMOS/UKST Southern Sky Catalogue"},
    {'E', CatalogCode::FK4, "FK4"},
    {'U', CatalogCode::GAIA_DR1, "Gaia DR1"},
    {'V', CatalogCode::GAIA_DR2, "Gaia DR2"},
    {'6', CatalogCode::GAIA_2016, "Gaia_2016"},
    {'W', CatalogCode::GAIA_DR3, "Gaia DR3"},
    {'X', CatalogCode::GAIA_EDR3, "Gaia EDR3"},
    {'3', CatalogCode::GAIA_INT, "Gaia_Int"},
    {'z', CatalogCode::GSC, "GSC (version unspecified)"},
    {'h', CatalogCode::GSC_1_0, "GSC 1.0"},
    {'i', CatalogCode::GSC_1_1, "GSC-1.1"},
    {'j', CatalogCode::GSC_1_2, "GSC-1.2"},
    {'k', CatalogCode::GSC_2_2, "GSC-2.2"},
    {'M', CatalogCode::GSC_2_3, "GSC-2.3"},
    {'m', CatalogCode::GSC_ACT, "GSC-ACT"},
    {'4', CatalogCode::GZ, "Giacobini-Zinner Catalogue"},
    {'y', CatalogCode::HIPPARCOS_1, "Hipparcos 1"},
    {'x', CatalogCode::HIPPARCOS_2, "Hipparcos 2"},
    {'H', CatalogCode::IDA93, "Ida93 Catalogue"},
    {'0', CatalogCode::IHW, "International Halley Watch"},
    {'^', CatalogCode::IRASPSC, "IRASPSC"},
    {'G', CatalogCode::LICK_GASPRA, "Lick Gaspra Catalogue"},
    {'$', CatalogCode::LSST2502, "Rubin photometric catalog"},
    {'P', CatalogCode::MPOSC3, "MPOSC 3"},
    {'v', CatalogCode::NOMAD, "NOMAD"},
    {'I', CatalogCode::PERTH_70, "Perth 70"},
    {'p', CatalogCode::PPM, "PPM"},
    {'t', CatalogCode::PPMXL, "PPM-XL"},
    {'1', CatalogCode::PS1_DR1, "PanSTARRS-1 DR1"},
    {'2', CatalogCode::PS1_DR2, "PanSTARRS-1 DR2"},
    {'C', CatalogCode::SAO, "SAO"},
    {'B', CatalogCode::SAO1984, "SAO 1984"},
    {'*', CatalogCode::SDSS_DR16, "SDSS DR16"},
    {'N', CatalogCode::SDSS_DR7, "SDSS DR7"},
    {'n', CatalogCode::SDSS_DR8, "SDSS DR8"},
    {'&', CatalogCode::SDSS_DR9, "SDSS DR9"},
    {'O', CatalogCode::SST_RC1, "SST-RC1"},
    {'R', CatalogCode::SST_RC4, "SST-RC4"},
    {'f', CatalogCode::TYCHO_1, "Tycho-1"},
    {'g', CatalogCode::TYCHO_2, "Tycho-2"},
    {'5', CatalogCode::USNO_UBAD, "USNO-UBAD"},
    {'9', CatalogCode::USNO_UBSC, "USNO Bright Star Catalog"},
    {'e', CatalogCode::UCAC1, "UCAC 1"},
    {'r', CatalogCode::UCAC2, "UCAC 2"},
    {'u', CatalogCode::UCAC3, "UCAC 3"},
    {'q', CatalogCode::UCAC4, "UCAC 4"},
    {'Y', CatalogCode::UCAC5, "UCAC 5"},
    {'S', CatalogCode::URAT1, "URAT 1"},
    {'T', CatalogCode::URAT2, "URAT 2"},
    {'a', CatalogCode::USNO_A1, "USNO-A1.0"},
    {'c', CatalogCode::USNO_A2, "USNO-A2.0"},
    {'o', CatalogCode::USNO_B1, "USNO B1.0"},
    {'s', CatalogCode::USNO_B2, "USNO B2.0"},
    {'b', CatalogCode::USNO_SA1, "USNO-SA1.0"},
    {'d', CatalogCode::USNO_SA2, "USNO-SA2.0"},
    {'#', CatalogCode::WISE, "WISE"},
    {'K', CatalogCode::YALE, "Yale"},
    {'7', CatalogCode::ZZCAT, "USNO Zodiacal Zone Catalog"},
}};

/// Display name of an observation type.
struct ObservationTypeName {
    ObservationType type;
    const char* name;
};

inline constexpr std::array<ObservationTypeName, 9> OBSERVATION_TYPE_NAMES{{
    {ObservationType::OPTICAL_RA_DEC, "Optical RA/Dec"},
    {ObservationType::OPTICAL_AZ_EL, "Optical Az/El"},
    {ObservationType::RADAR_RANGE, "Radar Range"},
    {ObservationType::RADAR_DOPPLER, "Radar Doppler"},
    {ObservationType::RADAR_RANGE_RATE, "Radar Range-Rate"},
    {ObservationType::PHOTOMETRY, "Photometry"},
    {ObservationType::OCCULTATION, "Occultation"},
    {ObservationType::SATELLITE_IMAGING, "Satellite"},
    {ObservationType::ROVING_OBSERVER, "Roving"},
}};

}  // namespace astdyn::observations

#endif  // ASTDYN_OBSERVATIONS_OBSERVATION_NAMES_HPP

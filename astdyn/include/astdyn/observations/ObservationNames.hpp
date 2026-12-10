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

/// Catalogues with an MPC code; every other code means UNKNOWN.
inline constexpr std::array<CatalogName, 17> CATALOG_NAMES{{
    {'a', CatalogCode::USNO_A2, "USNO-A2.0"},
    {'b', CatalogCode::USNO_B1, "USNO-B1.0"},
    {'c', CatalogCode::UCAC1, "UCAC-1"},
    {'d', CatalogCode::UCAC2, "UCAC-2"},
    {'e', CatalogCode::UCAC3, "UCAC-3"},
    {'f', CatalogCode::UCAC4, "UCAC-4"},
    {'g', CatalogCode::USNO_SA2, "USNO-SA2.0"},
    {'h', CatalogCode::TYCHO_1, "Tycho-1"},
    {'i', CatalogCode::TYCHO_2, "Tycho-2"},
    {'j', CatalogCode::GSC_1_2, "GSC-1.2"},
    {'k', CatalogCode::GSC_2_3, "GSC-2.3"},
    {'l', CatalogCode::CMC_14, "CMC-14"},
    {'m', CatalogCode::CMC_15, "CMC-15"},
    {'n', CatalogCode::PPMXL, "PPMXL"},
    {'o', CatalogCode::GAIA_DR1, "Gaia-DR1"},
    {'p', CatalogCode::GAIA_DR2, "Gaia-DR2"},
    {'q', CatalogCode::GAIA_DR3, "Gaia-DR3"},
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

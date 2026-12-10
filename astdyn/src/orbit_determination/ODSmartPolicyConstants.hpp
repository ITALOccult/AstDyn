#pragma once
/// Thresholds of the OD policy rules (see ODSmartPolicy.hpp).

#include <array>
#include <string_view>

namespace astdyn::orbit_determination::od_policy {

/// Specific orbital energy [AU²/d²] at or above which the orbit is treated
/// as parabolic/hyperbolic.
inline constexpr double UNBOUND_ENERGY_TOLERANCE = 1e-15;
/// Semi-major axis reported for unbound orbits: quasi-unbounded.
inline constexpr double UNBOUND_SMA_AU = 1e8;
inline constexpr double DEGREES_PER_HALF_TURN = 180.0;

/// Orbital classes.
inline constexpr double NEO_MAX_Q_AU = 1.3;
inline constexpr double MBA_MIN_A_AU = 2.0;
inline constexpr double MBA_MAX_A_AU = 3.3;
inline constexpr double COMET_MAX_Q_AU = 0.3;

/// Arc admissibility.
inline constexpr int MIN_OBSERVATIONS_FOR_ARC = 2;
inline constexpr int MIN_OBSERVATIONS_FOR_FIT = 10;
inline constexpr double MIN_ARC_DAYS = 60.0;
inline constexpr double DAYS_PER_JULIAN_YEAR = 365.25;

/// Force model rules.
inline constexpr double PPN_MAX_Q_AU = 0.5;
inline constexpr double YARKOVSKY_MIN_ARC_YEARS = 10.0;
/// Simplified MOID < 0.1 AU: the orbit crosses the 0.9-1.1 AU belt.
inline constexpr double EARTH_BELT_INNER_AU = 0.9;
inline constexpr double EARTH_BELT_OUTER_AU = 1.1;
inline constexpr double DEFAULT_STEP_DAYS = 0.5;
inline constexpr double CLOSE_APPROACH_STEP_DAYS = 0.1;
inline constexpr double MBA_STEP_DAYS = 1.0;

/// Observation weights [arcsec].
inline constexpr double DEFAULT_SIGMA_MAX_ARCSEC = 0.51;
inline constexpr double MODERN_SURVEY_SIGMA_ARCSEC = 0.5;
inline constexpr double PHOTOGRAPHIC_SIGMA_ARCSEC = 2.0;
inline constexpr double CCD_SIGMA_ARCSEC = 0.8;
/// MJD cutoff for "modern CCD era" (2000-01-01.5 ≈ MJD 51544).
inline constexpr double MJD_YEAR_2000 = 51544.0;

/// Modern space/large-aperture surveys (Gaia-calibrated or sub-arcsec PSF).
inline constexpr std::array<std::string_view, 11> MODERN_SURVEY_CODES{
    "F51", "F52",         // Pan-STARRS 1 & 2
    "G96", "703", "E12",  // Catalina / Mt. Lemmon / Siding Spring
    "I52",                // Oukaimeden
    "C51",                // WISE/NEOWISE
    "258",                // Gaia
    "T05", "T08",         // ATLAS Hawaii / Chile
    "568",                // Mauna Kea (Subaru/CFHT)
};

}  // namespace astdyn::orbit_determination::od_policy

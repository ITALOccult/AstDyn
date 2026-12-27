#pragma once
/// Defaults and fixed choices of the ioccultcalc command line.

#include <array>

#include "astdyn/pipeline/Export.hpp"

namespace ioccultcalc {

/// Search window and star limits when neither option nor key gives one.
inline constexpr double DEFAULT_DURATION_DAYS = 1.0;
inline constexpr double DEFAULT_MAG_LIMIT = 15.0;
/// Stars of a --star file were chosen by the caller: no magnitude cut.
inline constexpr double STAR_FILE_MAG_LIMIT = 99.0;
/// "*" expands to 1..objects.all_max.
inline constexpr int DEFAULT_ALL_ASTEROIDS_MAX = 1000;

/// system_bodies.<id> without physical data: placeholders, with a warning.
inline constexpr double PLACEHOLDER_SATELLITE_DIAMETER_KM = 10.0;
inline constexpr double PLACEHOLDER_SATELLITE_H_MAG = 15.0;
inline constexpr double UNSET_H_MAG = 999.0;
inline constexpr double DEFAULT_G_SLOPE = 0.15;

inline constexpr double MAS_PER_DEGREE = 3600000.0;
/// Zoom of the map drawn for each single event.
inline constexpr double SINGLE_EVENT_ZOOM = 4.0;

/// Where the observatory codes are looked for, and updated by default.
inline constexpr const char* OBSERVATORIES_FILE =
    "~/.ioccultcalc/observatories/ObsCodes.txt";

/// Exit codes: 0 done, 1 error, 3 refused network access in off-line mode,
/// 4 Gaia FPR required (diffcorr.gaia_fpr_required) and not available.
inline constexpr int EXIT_ERROR = 1;
inline constexpr int EXIT_OFFLINE_REFUSED = 3;
inline constexpr int EXIT_GAIA_FPR_MISSING = 4;
/// Off line, a requested orbit fit failed and the given orbit was used.
inline constexpr int EXIT_FIT_FAILED = 5;
/// Done, but some download failed and the result lacks its data: Gaia FPR
/// astrometry of a fit, orbit or physical data from Horizons, stars.
inline constexpr int EXIT_DOWNLOAD_FAILED = 6;

/// Room for an ISO 8601 date and time.
inline constexpr int TIME_TEXT_SIZE = 32;

/// Julian Date of 1970-01-01T00:00 UTC, the origin of std::time.
inline constexpr double UNIX_EPOCH_JD = 2440587.5;
/// JSON warning of an orbit fitted without the Gaia FPR it wanted.
inline constexpr const char* GAIA_FPR_MISSING_WARNING = "gaia_fpr_missing";

/// A JSON warning about the star, and what it means for the prediction.
struct StarWarningText {
    const char* warning;
    const char* consequence;
};
inline constexpr std::array<StarWarningText, 2> STAR_WARNING_TEXTS = {{
    {astdyn::pipeline::STAR_ERRORS_MISSING_WARNING,
     "senza errori Gaia, l'incertezza e' quella della sola orbita"},
    {astdyn::pipeline::STAR_COLOURS_MISSING_WARNING,
     "senza colori Gaia, V = G e il calo di luce e' approssimato"},
}};

/// Local copy of the DAMIT shape models, and their colours on the maps.
inline constexpr const char* DEFAULT_SHAPE_CACHE = "~/.ioccultcalc/damit";
inline constexpr const char* PRIMARY_SHAPE_COLOR = "#0f766e";
inline constexpr const char* INDICATIVE_SHAPE_COLOR = "#94a3b8";

}  // namespace ioccultcalc

#pragma once
/// AstDyS addresses and defaults of the AstDyS orbit fitter.

#include <array>
#include <utility>

namespace astdyn::io::astdys {

/// Extension -> format, checked in this order.
inline constexpr std::array<std::pair<const char*, const char*>, 6>
    EXTENSION_FORMATS = {{
        {".rwo", "rwo"},
        {".eq1", "eq1"},
        {".oel", "oel"},
        {".json", "json"},
        {".txt", "mpc"},
        {".obs", "mpc"},
    }};

/// AstDyS folders of the elements and observations of numbered asteroids.
inline constexpr const char* ELEMENTS_URL =
    "https://newton.spacedys.com/~astdys2/propsynth/numbered/";
inline constexpr const char* OBSERVATIONS_URL =
    "https://newton.spacedys.com/~astdys2/mpcobs/numbered/";

/// Older observations are skipped: their Earth orientation is uncertain.
inline constexpr int FIRST_OBSERVATION_YEAR = 1970;

/// Differential corrections defaults of the JSON configuration file.
inline constexpr int DEFAULT_MAX_ITERATIONS = 20;
inline constexpr double DEFAULT_CONVERGENCE_THRESHOLD = 1e-6;

/// Arcseconds in a degree, for the inclination difference.
inline constexpr double ARCSEC_PER_DEG = 3600.0;

}  // namespace astdyn::io::astdys

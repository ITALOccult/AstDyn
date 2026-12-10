#pragma once
/// Defaults, printed formats and texts of the astdyn development program.

namespace astdyn_main {

/// Initial orbit used when only some elements are given.
inline constexpr double DEFAULT_EPOCH_MJD = 60000.0;
inline constexpr double DEFAULT_A_AU = 2.5;
inline constexpr double DEFAULT_E = 0.1;
inline constexpr double DEFAULT_I_DEG = 10.0;
inline constexpr double DEFAULT_OMEGA_DEG = 80.0;
inline constexpr double DEFAULT_NODE_DEG = 45.0;
inline constexpr double DEFAULT_M_DEG = 30.0;

/// Ephemeris step [days], MOID planet (3 = Earth), fit settings.
inline constexpr double DEFAULT_EPHEMERIS_STEP_DAYS = 1.0;
inline constexpr int DEFAULT_MOID_PLANET = 3;
inline constexpr int DEFAULT_MAX_ITERATIONS = 10;
inline constexpr double DEFAULT_TOLERANCE = 1e-12;

/// --ephem takes START END STEP.
inline constexpr int EPHEMERIS_VALUE_COUNT = 3;

/// Printed digits: ephemeris, close approaches and MOID, summary RMS.
inline constexpr int EPHEMERIS_DIGITS = 9;
inline constexpr int APPROACH_DIGITS = 6;
inline constexpr int RMS_DIGITS = 3;

/// Relative velocity AU/day -> km/s, and the Earth radius used for the
/// distance in radii of every body.
inline constexpr double KM_PER_AU = 149597870.7;
inline constexpr double SECONDS_PER_DAY = 86400.0;
inline constexpr double EARTH_RADIUS_KM = 6378.137;

inline constexpr const char* BANNER =
    "\n"
    "╔═══════════════════════════════════════════════════════════════╗\n"
    "║                         ASTDYN C++                            ║\n"
    "║          Orbit Determination from Observations                ║\n"
    "║                                                               ║\n"
    "║  Conversion from Fortran orbit fitting software (Milani & Gronchi)"
    "           ║\n"
    "╚═══════════════════════════════════════════════════════════════╝\n\n";

inline constexpr const char* RULE =
    "═══════════════════════════════════════════════════════════";

inline constexpr const char* USAGE_OPTIONS =
    "OPTIONS:\n"
    "  -o PREFIX       Output file prefix (default: astdyn)\n"
    "  -v              Verbose output (default: on)\n"
    "  -q              Quiet mode\n"
    "  -i N            Maximum iterations (default: 10)\n"
    "  -t TOL          Integration tolerance (default: 1e-12)\n"
    "\n"
    "INITIAL ORBIT (optional):\n"
    "  -epoch MJD      Epoch (MJD TDB)\n"
    "  -a AU           Semi-major axis (AU)\n"
    "  -e              Eccentricity\n"
    "  -i DEG          Inclination (degrees)\n"
    "  -omega DEG      Argument of perihelion (degrees)\n"
    "  -Omega DEG      Longitude of ascending node (degrees)\n"
    "  -M DEG          Mean anomaly (degrees)\n"
    "\n"
    "EPHEMERIS:\n"
    "  --ephem START END STEP   Generate ephemeris (MJD, days)\n"
    "  --no-ephem               Skip ephemeris generation\n"
    "\n"
    "CLOSE APPROACHES:\n"
    "  --ca START END           Search close approaches (MJD)\n"
    "  --no-ca                  Skip close approach search\n"
    "  --moid PLANET            Compute MOID with planet (1=Merc, "
    "3=Earth, etc)\n"
    "\n"
    "EXAMPLES:\n";

/// Usage examples, each after the program name.
inline constexpr const char* USAGE_EXAMPLES[] = {
    " observations.txt\n", " -o asteroid99 -i 15 obs.txt\n",
    " --ephem 60000 61000 10 obs.txt\n",
    " --moid 3 obs.txt   # MOID with Earth\n"};

}  // namespace astdyn_main

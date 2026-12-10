/**
 * @file AstDynEngineDefaults.hpp
 * @brief Values AstDynEngine uses when a configuration file leaves a key
 *        out, and other fixed numbers of the engine (constants only).
 */
#ifndef ASTDYN_ASTDYN_ENGINE_DEFAULTS_HPP
#define ASTDYN_ASTDYN_ENGINE_DEFAULTS_HPP

namespace astdyn::engine_defaults {

/// Integrator. Tolerance 1e-14 since 2026-12-05: RKF78 on (9091) against
/// Horizons after 3000 days, 41 km at 1e-12, 5.8 km at 1e-13, 0.067 km at
/// 1e-14. On (3830), 565 days, against RADAU at 1e-13: 55 km at 1e-11,
/// 1.5 km at 1e-12, 0.07 km at 1e-13, straight onto the shadow track.
inline constexpr double STEP_SIZE_DAYS = 0.1;
inline constexpr double TOLERANCE = 1e-14;
inline constexpr double AAS_PRECISION = 1e-2;

/// Occultation filters.
inline constexpr double MIN_SUN_ALTITUDE_DEG = -12.0;
inline constexpr double MIN_OBJECT_ALTITUDE_DEG = 10.0;
inline constexpr double MIN_MOON_DISTANCE_DEG = 5.0;
inline constexpr double MIN_MAG_DROP = 0.05;
inline constexpr double MAX_STAR_MAGNITUDE = 16.0;
inline constexpr double MAX_SHADOW_DISTANCE_KM = 10000.0;
inline constexpr double MAX_GAIA_RUWE = 99.0;
inline constexpr double MAX_MOON_PHASE = 1.0;

/// An observation weighted out (sigma of hundreds of arcsec, the .rwo
/// "999") is unaffected by a few arcsec of parallax and does not need its
/// station.
inline constexpr double NEGLIGIBLE_WEIGHT_SIGMA_ARCSEC = 100.0;

/// Lines read at the top of an observation file to recognise a .rwo.
inline constexpr int RWO_HEADER_PROBE_LINES = 8;

/// MOID returned when there is no orbit.
inline constexpr double NO_ORBIT_MOID = 1e9;
/// Distance given to a star's apparent place [AU].
inline constexpr double STAR_DISTANCE_AU = 1000.0;

/// Decimals of the plain-text orbit export and indentation of the JSON one.
inline constexpr int EXPORT_DIGITS = 10;
inline constexpr int JSON_INDENT = 4;

}  // namespace astdyn::engine_defaults

#endif  // ASTDYN_ASTDYN_ENGINE_DEFAULTS_HPP

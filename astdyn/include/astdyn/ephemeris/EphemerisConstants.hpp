/**
 * @file EphemerisConstants.hpp
 * @brief Accuracy of the ephemerides and settings of PositionCalculator.
 */
#ifndef ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP
#define ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP

namespace astdyn::ephemeris {

/// Nominal accuracy of the JPL DE441 positions [arcsec] (about 1 mas).
inline constexpr double DE441_ACCURACY_ARCSEC = 0.001;

/// PositionCalculator Kepler solver: above this eccentricity start from pi.
inline constexpr double KEPLER_HIGH_ECCENTRICITY = 0.8;

/// PositionCalculator Kepler solver: Newton iterations.
inline constexpr int KEPLER_NEWTON_ITERATIONS = 10;

/// PositionCalculator Kepler solver: convergence on E [rad].
inline constexpr double KEPLER_NEWTON_TOLERANCE = 1e-12;

/// Asteroid fit: first integration step [days].
inline constexpr double FIT_INITIAL_STEP_DAYS = 0.5;

/// Asteroid fit: integrator tolerance.
inline constexpr double FIT_TOLERANCE = 1e-12;

/// Asteroid fit: largest outlier rejection threshold [sigma].
inline constexpr double FIT_OUTLIER_MAX_SIGMA = 10.0;

/// Asteroid fit: smallest outlier rejection threshold [sigma].
inline constexpr double FIT_OUTLIER_MIN_SIGMA = 3.0;

/// NAIF codes that DE441Provider reads. Planetary systems are read at their
/// barycentres (1..9, as CelestialBody numbers them); the Earth and the Moon
/// are stored relative to the Earth-Moon barycentre.
inline constexpr int NAIF_MERCURY_BARYCENTER = 1;
inline constexpr int NAIF_PLUTO_BARYCENTER = 9;
inline constexpr int NAIF_EARTH_MOON_BARYCENTER = 3;
inline constexpr int NAIF_SUN_CODE = 10;
inline constexpr int NAIF_EARTH = 399;
inline constexpr int NAIF_MOON = 301;

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP

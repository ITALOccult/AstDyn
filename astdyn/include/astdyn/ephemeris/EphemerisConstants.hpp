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

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_EPHEMERIS_EPHEMERIS_CONSTANTS_HPP

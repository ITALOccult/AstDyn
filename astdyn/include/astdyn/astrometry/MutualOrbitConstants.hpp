/**
 * @file MutualOrbitConstants.hpp
 * @brief Constants of the Keplerian mutual orbit of asteroid satellites.
 */
#ifndef ASTDYN_ASTROMETRY_MUTUAL_ORBIT_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_MUTUAL_ORBIT_CONSTANTS_HPP

#include "astdyn/core/Constants.hpp"

namespace astdyn::astrometry {

/// 4 pi^2 of Kepler's third law, mu = 4 pi^2 a^3 / P^2.
inline constexpr double FOUR_PI_SQUARED =
    4.0 * constants::PI * constants::PI;

/// Above this eccentricity Newton starts from E = pi instead of E = M.
inline constexpr double KEPLER_HIGH_ECCENTRICITY = 0.8;

/// Newton iterations allowed for Kepler's equation.
inline constexpr int KEPLER_MAX_ITERATIONS = 50;

/// Newton stops when the correction is below this [rad].
inline constexpr double KEPLER_TOLERANCE_RAD = 1e-14;

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_MUTUAL_ORBIT_CONSTANTS_HPP

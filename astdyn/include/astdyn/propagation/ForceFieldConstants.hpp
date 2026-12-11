/**
 * @file ForceFieldConstants.hpp
 * @brief Numeric factors of the ForceField terms (constants only).
 */
#ifndef ASTDYN_PROPAGATION_FORCE_FIELD_CONSTANTS_HPP
#define ASTDYN_PROPAGATION_FORCE_FIELD_CONSTANTS_HPP

#include "astdyn/core/Constants.hpp"

namespace astdyn::propagation::force_field {

/// Astronomical unit [m].
inline constexpr double AU_M = constants::AU * 1000.0;
/// Converts m/s^2 to AU/day^2.
inline constexpr double MS2_TO_AU_D2 = constants::SECONDS_PER_DAY *
                                       constants::SECONDS_PER_DAY /
                                       (constants::AU * 1000.0);

/// Exponents of 1/r^3 (point mass) and 1/r^5 (zonal J2) terms.
inline constexpr int CUBE = 3;
inline constexpr int FIFTH_POWER = 5;

/// Zonal J2 acceleration: a = -3/2 GM J2 R^2 / r^5 (x (1 - 5 z^2/r^2),
/// y (1 - 5 z^2/r^2), z (3 - 5 z^2/r^2)).
inline constexpr double J2_FACTOR = 1.5;
inline constexpr double J2_Z2_FACTOR = 5.0;
inline constexpr double J2_AXIAL_TERM = 3.0;

/// Below this distance from the Earth its J2 is not applied [AU].
inline constexpr double MIN_EARTH_DISTANCE_AU = 1e-6;

/// Perturbers of the N-body term: the eight planets, then the Moon.
inline constexpr int PLANET_COUNT = 8;
inline constexpr int PLANET_AND_MOON_COUNT = 9;

/// Dominant J2 eigenvalue of the gradient: |15 C / r^5|, C = 1/2 mu J2 R^2.
inline constexpr double J2_SPECTRAL_FACTOR = 15.0;
inline constexpr double HALF = 0.5;

/// Central differences of the minor terms (Earth J2, non-gravitational):
/// steps relative to |r| and |v|. Truncation ~step^2 and rounding
/// ~1e-16/step of a term already ~1e-8 of the Kepler gradient.
inline constexpr double JACOBIAN_RELATIVE_STEP = 1e-6;

/// Relativity (PPN, one body): a = mu/(c^2 r^3) (T1 r + T2 v) with
/// T1 = 2 (beta + gamma) mu / r - gamma v^2 and T2 = 2 (1 + gamma) r.v;
/// d(1/r^3)/dr = -3 r / r^5.
inline constexpr double PPN_FACTOR = 2.0;
inline constexpr double INVERSE_CUBE_DERIVATIVE = 3.0;

}  // namespace astdyn::propagation::force_field

#endif  // ASTDYN_PROPAGATION_FORCE_FIELD_CONSTANTS_HPP

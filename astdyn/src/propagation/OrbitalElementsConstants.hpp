/**
 * @file OrbitalElementsConstants.hpp
 * @brief Unit factors, tolerances and J2 coefficients of the orbital
 *        element conversions (constants only).
 */
#ifndef ASTDYN_SRC_PROPAGATION_ORBITAL_ELEMENTS_CONSTANTS_HPP
#define ASTDYN_SRC_PROPAGATION_ORBITAL_ELEMENTS_CONSTANTS_HPP

#include "astdyn/core/Constants.hpp"

namespace astdyn::propagation::elements_constants {

/// Astronomical unit [m] and AU/day [m/s].
inline constexpr double AU_M = constants::AU * constants::METERS_PER_KM;
inline constexpr double AU_PER_DAY_M_S = AU_M / constants::SECONDS_PER_DAY;

/// GM: m³/s² -> AU³/day² and back.
inline constexpr double M3_S2_TO_AU3_D2 =
    (constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY) /
    (AU_M * AU_M * AU_M);
inline constexpr double AU3_D2_TO_M3_S2 =
    (AU_M * AU_M * AU_M) /
    (constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY);

/// Zero energy (parabola), node vector and eccentricity [SI].
inline constexpr double DEGENERATE_TOLERANCE = 1e-10;

/// |1 + cos i| below which the orbit is taken as exactly retrograde, and the
/// value tan(i/2) is clamped to there.
inline constexpr double RETROGRADE_TOLERANCE = 1e-10;
inline constexpr double RETROGRADE_TAN_HALF_I = 1.0 / RETROGRADE_TOLERANCE;

/// J2 short-period terms: de = (k/8) e η (1 - 11 cos²i) sin 2ν,
/// dω = (k/8) (4 - 5 sin²i) (2 + e cos ν) sin 2ν / η.
inline constexpr double J2_SHORT_PERIOD_DIVISOR = 8.0;
inline constexpr double J2_ECCENTRICITY_COS2_FACTOR = 11.0;
inline constexpr double J2_PERIHELION_BASE = 4.0;
inline constexpr double J2_PERIHELION_SIN2_FACTOR = 5.0;

/// η below which the singular perihelion correction is skipped.
inline constexpr double MIN_ETA = 1e-10;

/// Semi-major axis range [AU] that receives planetary periodic corrections.
inline constexpr double PLANETARY_CORRECTION_MIN_AU = 1.8;
inline constexpr double PLANETARY_CORRECTION_MAX_AU = 4.0;

/// GM [AU³/day²] below which the Sun's is used.
inline constexpr double MIN_GRAVITATIONAL_PARAMETER = 1e-10;

/// Fixed-point iterations of osculating_to_mean.
inline constexpr int OSCULATING_TO_MEAN_ITERATIONS = 10;

}  // namespace astdyn::propagation::elements_constants

#endif  // ASTDYN_SRC_PROPAGATION_ORBITAL_ELEMENTS_CONSTANTS_HPP

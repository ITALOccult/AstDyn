/**
 * @file AstrometricCorrectionsConstants.hpp
 * @brief Limits of the aberration and light deflection corrections.
 */
#ifndef ASTDYN_ASTROMETRY_ASTROMETRIC_CORRECTIONS_CONSTANTS_HPP
#define ASTDYN_ASTROMETRY_ASTROMETRIC_CORRECTIONS_CONSTANTS_HPP

namespace astdyn::astrometry {

/// Below this observer-Sun distance no deflection is applied [m].
inline constexpr double MIN_DEFLECTION_SUN_DISTANCE_M = 1000.0;

/// ERFA eraLd floor on 1 + p.e, divided by max(d_au^2, 1).
inline constexpr double ERFA_DEFLECTION_LIMIT = 1.0e-6;

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_ASTROMETRIC_CORRECTIONS_CONSTANTS_HPP

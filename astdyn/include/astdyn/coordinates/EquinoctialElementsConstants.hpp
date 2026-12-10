/**
 * @file EquinoctialElementsConstants.hpp
 * @brief Tolerances and finite-difference steps of the equinoctial elements
 *        (constants only).
 */
#ifndef ASTDYN_COORDINATES_EQUINOCTIAL_ELEMENTS_CONSTANTS_HPP
#define ASTDYN_COORDINATES_EQUINOCTIAL_ELEMENTS_CONSTANTS_HPP

namespace astdyn::coordinates::equinoctial {

/// Orbit regimes.
inline constexpr double CIRCULAR_TOLERANCE = 1e-6;
inline constexpr double EQUATORIAL_TOLERANCE = 1e-6;

/// Central-difference steps of the Jacobian: a (relative, then the floor),
/// h, k, p, q and the mean longitude.
inline constexpr double RELATIVE_SEMI_MAJOR_AXIS_STEP = 1e-5;
inline constexpr double MIN_SEMI_MAJOR_AXIS_STEP_KM = 1e-5;
inline constexpr double NONSINGULAR_ELEMENT_STEP = 1e-6;
inline constexpr double MEAN_LONGITUDE_STEP_RAD = 1e-7;

}  // namespace astdyn::coordinates::equinoctial

#endif  // ASTDYN_COORDINATES_EQUINOCTIAL_ELEMENTS_CONSTANTS_HPP

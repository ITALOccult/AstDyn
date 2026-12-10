/**
 * @file CelestialToTerrestrialConstants.hpp
 * @brief Coefficients of the IAU 2006 precession (Fukushima-Williams) and of
 *        the Earth Rotation Angle, as ERFA.
 */
#ifndef ASTDYN_COORDINATES_CELESTIAL_TO_TERRESTRIAL_CONSTANTS_HPP
#define ASTDYN_COORDINATES_CELESTIAL_TO_TERRESTRIAL_CONSTANTS_HPP

namespace astdyn::coordinates::c2t {

inline constexpr double ARCSEC_TO_RAD = 4.848136811095359935899141e-6;
inline constexpr double TWO_PI = 6.283185307179586476925287;

/// c0 + c1 t + ... + c5 t^5 [arcsec], t in Julian centuries TT since J2000.
struct QuinticArcsec {
    double c0, c1, c2, c3, c4, c5;
};

// Fukushima-Williams angles, IAU 2006 (ERFA eraPfw06).
inline constexpr QuinticArcsec FW_GAMMA_BAR{
    -0.052928, 10.556378, 0.4932044, -0.00031238, -0.000002788, 0.0000000260};
inline constexpr QuinticArcsec FW_PHI_BAR{84381.412819, -46.811016,
                                          0.0511268,    0.00053289,
                                          -0.000000440, -0.0000000176};
inline constexpr QuinticArcsec FW_PSI_BAR{-0.041775,    5038.481484,
                                          1.5584175,    -0.00018522,
                                          -0.000026452, -0.0000000148};
inline constexpr QuinticArcsec FW_EPSILON_A{
    84381.406, -46.836769, -0.0001831, 0.00200340, -0.000000576, -0.0000000434};

/// Earth Rotation Angle: 2 pi (UT1 fraction of day + c0 + rate * Du).
inline constexpr double ERA_AT_J2000_TURNS = 0.7790572732640;
inline constexpr double ERA_RATE_TURNS_PER_DAY = 0.00273781191135448;

/// b^2 - 4 a c of the quadratic of the shadow axis and the ellipsoid.
inline constexpr double DISCRIMINANT_FACTOR = 4.0;

}  // namespace astdyn::coordinates::c2t

#endif  // ASTDYN_COORDINATES_CELESTIAL_TO_TERRESTRIAL_CONSTANTS_HPP

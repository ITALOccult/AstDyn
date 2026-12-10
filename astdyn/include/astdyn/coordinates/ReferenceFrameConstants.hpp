/**
 * @file ReferenceFrameConstants.hpp
 * @brief Frame bias, obliquity and Earth rotation constants of
 *        ReferenceFrame (constants only).
 */
#ifndef ASTDYN_COORDINATES_REFERENCE_FRAME_CONSTANTS_HPP
#define ASTDYN_COORDINATES_REFERENCE_FRAME_CONSTANTS_HPP

namespace astdyn::coordinates::frame_constants {

/// ICRS -> J2000 (FK5) frame bias angles [arcsec].
inline constexpr double FRAME_BIAS_XI0_ARCSEC = -0.0166170;
inline constexpr double FRAME_BIAS_ETA0_ARCSEC = -0.0068192;
inline constexpr double FRAME_BIAS_DALPHA0_ARCSEC = -0.0146;

/// Obliquita' che DEFINISCE il frame ECLIPJ2000, in arcsec (IAU 1976).
///
/// Non quella IAU 2006 (84381.406) che la serie `mean_obliquity` da' a
/// J2000. La differenza e' di 42 mas, e non e' una questione di accuratezza:
/// gli elementi orbitali di AstDyS, NEODyS e JPL sono riferiti a un piano
/// eclittico costruito con QUESTO angolo, e ruotarli con un altro introduce
/// una rotazione spuria — 55 km sulla traccia d'ombra di (316) Goberta a
/// 2.73 AU. Occult4 fa lo stesso: tiene due costanti distinte e usa questa
/// nel modulo delle occultazioni.
inline constexpr double OBLIQUITY_ECLIPJ2000_ARCSEC = 84381.448;

/// IAU 2006 mean obliquity polynomial in Julian centuries [arcsec].
inline constexpr double OBLIQUITY_0_ARCSEC = 84381.406;
inline constexpr double OBLIQUITY_1_ARCSEC = 46.836769;
inline constexpr double OBLIQUITY_2_ARCSEC = 0.0001831;
inline constexpr double OBLIQUITY_3_ARCSEC = 0.00200340;
inline constexpr double OBLIQUITY_4_ARCSEC = 0.000000576;
inline constexpr double OBLIQUITY_5_ARCSEC = 0.0000000434;

/// Earth Rotation Angle: ERA = 2π (ERA_0 + ERA_1 (MJD_UT1 - ERA_EPOCH_MJD)).
inline constexpr double ERA_0 = 0.7790572732640;
inline constexpr double ERA_1 = 1.00273781191135448;
inline constexpr double ERA_EPOCH_MJD = 51544.5;

/// GMST at 0h UT1 [s] in Julian centuries, and the sidereal/solar day ratio.
inline constexpr double GMST_0_S = 24110.54841;
inline constexpr double GMST_1_S = 8640184.812866;
inline constexpr double GMST_2_S = 0.093104;
inline constexpr double GMST_3_S = 6.2e-6;
inline constexpr double SIDEREAL_PER_SOLAR_DAY = 1.00273790935;

/// Earth rotation rate [rad/s] (Coriolis term of ITRF velocities).
inline constexpr double EARTH_ROTATION_RAD_S = 7.292115e-5;

}  // namespace astdyn::coordinates::frame_constants

#endif  // ASTDYN_COORDINATES_REFERENCE_FRAME_CONSTANTS_HPP

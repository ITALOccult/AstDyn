/**
 * @file CelestialToTerrestrial.hpp
 * @brief Typed IAU 2006/2000A celestial-to-terrestrial transformation.
 *
 *     [ITRF] = W(t) * R(ERA) * Q(t) * [GCRF]
 *
 * Every rotation below carries its endpoints AND its time scale in the type, so
 * the two mistakes that actually cost us cannot be written:
 *
 *   era_rotation(ut1) * p_gcrf          // ERROR: Rotation<CIRS,TIRS> *
 * Vec3<GCRF> cip_rotation(some_ut1_epoch)        // ERROR: EpochUT1 is not
 * EpochTT
 *
 * Nutation IAU 2000A (full series), CIO locator s (IAU 2006), polar motion from
 * the IERS file read by time::load_dut1_data. Tested against ERFA eraC2t06a
 * (tests/test_celestial_to_terrestrial_erfa.cpp).
 */
#ifndef ASTDYN_COORDINATES_CELESTIAL_TO_TERRESTRIAL_HPP
#define ASTDYN_COORDINATES_CELESTIAL_TO_TERRESTRIAL_HPP

#include "astdyn/math/Rotation.hpp"
#include "astdyn/math/Vec3.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/coordinates/GeodeticTypes.hpp"
#include "astdyn/core/physics_types.hpp"
#include <optional>

namespace astdyn::coordinates {

/// Bias-precession-nutation Q(t): GCRF -> CIRS. Requires TT.
[[nodiscard]] math::Rotation<core::GCRF, core::CIRS> cip_rotation(
    time::EpochTT tt);

/// Earth rotation R(ERA): CIRS -> TIRS. Requires UT1, never UTC.
[[nodiscard]] math::Rotation<core::CIRS, core::TIRS> era_rotation(
    time::EpochUT1 ut1);

/// Polar motion W(t): TIRS -> ITRF, from the pole coordinates and the TIO
/// locator s'.
[[nodiscard]] math::Rotation<core::TIRS, core::ITRF> polar_motion_rotation(
    time::EpochTT tt, const time::PolarMotion& pole);

/// The full chain, with the given pole coordinates.
[[nodiscard]] math::Rotation<core::GCRF, core::ITRF> gcrf_to_itrf(
    time::EpochTT tt, time::EpochUT1 ut1, const time::PolarMotion& pole);

/// The full chain, with the pole coordinates of the IERS file
/// (time::get_polar_motion). Composition order is enforced by the type system.
[[nodiscard]] math::Rotation<core::GCRF, core::ITRF> gcrf_to_itrf(
    time::EpochTT tt, time::EpochUT1 ut1);

/// Earth Rotation Angle (IAU 2000).
[[nodiscard]] astrometry::Angle earth_rotation_angle(time::EpochUT1 ut1);

/// Right ascension and declination on the true equator and equinox of date.
struct EquatorOfDatePlace {
    astrometry::Angle ra;
    astrometry::Angle dec;
};

/**
 * @brief Apparent place: ICRS -> true equator and equinox of date.
 *
 * Applies bias, precession and nutation. Annual aberration (up to 20.5") is NOT
 * applied, so this is the "of date" position rather than the fully apparent
 * one.
 */
[[nodiscard]] EquatorOfDatePlace apparent_place(time::EpochTT tt,
                                                astrometry::Angle ra_icrs,
                                                astrometry::Angle dec_icrs);

/// CIP coordinates X, Y in GCRS (IAU 2006/2000A).
void cip_xy(time::EpochTT tt, astrometry::Angle& X, astrometry::Angle& Y);

/// A point on the Earth's surface. The latitude type is geodetic by
/// construction, so a geocentric one cannot be stored here by accident.
struct SurfacePoint {
    GeodeticLatitude lat;
    astrometry::Angle lon;
};

/// The shadow axis: through the fundamental-plane point (xi, eta), parallel
/// to the star direction.
struct ShadowAxis {
    physics::Distance xi;
    physics::Distance eta;
    math::Direction<core::GCRF> star_dir;
};

/**
 * @brief Intersect the shadow axis with the ellipsoid.
 *
 * The axis passes through the fundamental-plane point (xi, eta) parallel to the
 * star direction. Returns the star-facing intersection, or nullopt on a miss.
 *
 * Note the signature: the star direction is a Direction<GCRF>, so a vector in
 * any other frame is rejected at compile time, and the two epochs cannot be
 * swapped because EpochTT and EpochUT1 are distinct types.
 */
[[nodiscard]] std::optional<SurfacePoint> shadow_point(
    const ShadowAxis& axis, time::EpochTT tt, time::EpochUT1 ut1,
    const Ellipsoid& ellipsoid = Ellipsoid::wgs84());

/**
 * @brief Rotation of fundamental-plane coordinates (xi, eta) from axes on the
 *        J2000 equator to axes on the true equator of date, at the star.
 *
 * The occelmnt Besselian elements, like their sub-star point, are of date.
 */
[[nodiscard]] Eigen::Matrix2d fundamental_plane_j2000_to_date(time::EpochTT tt,
                                                              double ra_rad,
                                                              double dec_rad);

}  // namespace astdyn::coordinates

#endif

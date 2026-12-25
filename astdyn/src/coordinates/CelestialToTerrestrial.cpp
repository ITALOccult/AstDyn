#include "astdyn/coordinates/CelestialToTerrestrial.hpp"

#include "CelestialToTerrestrialConstants.hpp"
#include "ElementaryRotations.hpp"
#include "astdyn/coordinates/Nutation.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>

namespace astdyn::coordinates {
namespace {

using namespace c2t;
using namespace rotations;

double julian_centuries_tt(time::EpochTT tt) {
    return (tt.jd() - constants::JD2000) / constants::DAYS_PER_CENTURY;
}

/// Tilt [rad] of the celestial pole at @p x, @p y from the GCRS pole.
double pole_tilt_rad(double x, double y) {
    const double r2 = x * x + y * y;
    return std::atan(std::sqrt(r2 / (1.0 - r2)));
}

}  // namespace

math::Rotation<core::GCRF, core::CIRS> cip_rotation(time::EpochTT tt) {
    astrometry::Angle Xa, Ya;
    cip_xy(tt, Xa, Ya);
    const double X = Xa.to_rad(), Y = Ya.to_rad();
    const double s = cio_locator_rad(julian_centuries_tt(tt), X, Y);
    const double e = (X * X + Y * Y > 0.0) ? std::atan2(Y, X) : 0.0;
    return math::Rotation<core::GCRF, core::CIRS>::from_matrix_unchecked(
        Rz(-(e + s)) * Ry(pole_tilt_rad(X, Y)) * Rz(e));
}

astrometry::Angle earth_rotation_angle(time::EpochUT1 ut1) {
    const double jd = ut1.jd();
    const double tu = jd - constants::JD2000;
    const double f = std::fmod(jd, 1.0);
    double era =
        TWO_PI * (f + ERA_AT_J2000_TURNS + ERA_RATE_TURNS_PER_DAY * tu);
    era = std::fmod(era, TWO_PI);
    if (era < 0.0) era += TWO_PI;
    return astrometry::Angle::from_rad(era);
}

math::Rotation<core::CIRS, core::TIRS> era_rotation(time::EpochUT1 ut1) {
    return math::Rotation<core::CIRS, core::TIRS>::from_matrix_unchecked(
        Rz(earth_rotation_angle(ut1).to_rad()));
}

math::Rotation<core::TIRS, core::ITRF> polar_motion_rotation(
    time::EpochTT tt, const time::PolarMotion& pole) {
    const double x_rad = pole.x_arcsec * ARCSEC_TO_RAD,
                 y_rad = pole.y_arcsec * ARCSEC_TO_RAD;
    const double s_prime = tio_locator_rad(julian_centuries_tt(tt));
    return math::Rotation<core::TIRS, core::ITRF>::from_matrix_unchecked(
        Rx(-y_rad) * Ry(-x_rad) * Rz(s_prime));
}

math::Rotation<core::GCRF, core::ITRF> gcrf_to_itrf(
    time::EpochTT tt, time::EpochUT1 ut1, const time::PolarMotion& pole) {
    // Reads exactly like the IAU formula: [ITRF] = W * R(ERA) * Q(t) * [GCRF].
    // Any other order is a compile error.
    return polar_motion_rotation(tt, pole) * era_rotation(ut1) *
           cip_rotation(tt);
}

math::Rotation<core::GCRF, core::ITRF> gcrf_to_itrf(time::EpochTT tt,
                                                    time::EpochUT1 ut1) {
    // The IERS table is daily: looking it up at UT1 instead of UTC (< 1 s
    // apart) changes nothing.
    return gcrf_to_itrf(tt, ut1, time::get_polar_motion(ut1.mjd()));
}

}  // namespace astdyn::coordinates

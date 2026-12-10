#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/coordinates/Nutation.hpp"
#include "astdyn/time/TimeScale.hpp"
#include <cmath>
#include <algorithm>

namespace astdyn::coordinates {
namespace {

using core::CIRS;
using core::GCRF;
using core::ITRF;
using core::TIRS;
using math::Rotation;

constexpr double DAS2R = 4.848136811095359935899141e-6;
constexpr double D2PI = 6.283185307179586476925287;

// Elementary rotations, SOFA convention (they act on coordinates).
// Untagged on purpose: they are building blocks, never exposed.
inline Eigen::Matrix3d Rx(double a) {
    double s = std::sin(a), c = std::cos(a);
    Eigen::Matrix3d m;
    m << 1, 0, 0, 0, c, s, 0, -s, c;
    return m;
}
inline Eigen::Matrix3d Ry(double a) {
    double s = std::sin(a), c = std::cos(a);
    Eigen::Matrix3d m;
    m << c, 0, -s, 0, 1, 0, s, 0, c;
    return m;
}
inline Eigen::Matrix3d Rz(double a) {
    double s = std::sin(a), c = std::cos(a);
    Eigen::Matrix3d m;
    m << c, s, 0, -s, c, 0, 0, 0, 1;
    return m;
}

void precession_fw06(double t, double& gamb, double& phib, double& psib,
                     double& epsa) {
    gamb = (-0.052928 +
            (10.556378 +
             (0.4932044 +
              (-0.00031238 + (-0.000002788 + 0.0000000260 * t) * t) * t) *
                 t) *
                t) *
           DAS2R;
    phib = (84381.412819 +
            (-46.811016 +
             (0.0511268 +
              (0.00053289 + (-0.000000440 - 0.0000000176 * t) * t) * t) *
                 t) *
                t) *
           DAS2R;
    psib = (-0.041775 +
            (5038.481484 +
             (1.5584175 +
              (-0.00018522 + (-0.000026452 - 0.0000000148 * t) * t) * t) *
                 t) *
                t) *
           DAS2R;
    epsa = (84381.406 +
            (-46.836769 +
             (-0.0001831 +
              (0.00200340 + (-0.000000576 - 0.0000000434 * t) * t) * t) *
                 t) *
                t) *
           DAS2R;
}

}  // namespace

namespace {
/// Bias-precession-nutation matrix (IAU 2006/2000A): GCRS -> true of date.
Eigen::Matrix3d bpn_matrix(double jd_tt) {
    const double t = (jd_tt - 2451545.0) / 36525.0;
    double gamb, phib, psib, epsa;
    precession_fw06(t, gamb, phib, psib, epsa);
    const NutationAngles nutation = nutation_iau2006a(t);
    return Rx(-(epsa + nutation.obliquity_rad)) *
           Rz(-(psib + nutation.longitude_rad)) * Rx(phib) * Rz(gamb);
}

double julian_centuries_tt(time::EpochTT tt) {
    return (tt.jd() - 2451545.0) / 36525.0;
}
}  // namespace

void apparent_place(time::EpochTT tt, astrometry::Angle ra_icrs,
                    astrometry::Angle dec_icrs, astrometry::Angle& ra_date,
                    astrometry::Angle& dec_date) {
    const double a = ra_icrs.to_rad(), d = dec_icrs.to_rad();
    const Eigen::Vector3d v(std::cos(d) * std::cos(a),
                            std::cos(d) * std::sin(a), std::sin(d));
    const Eigen::Vector3d w = bpn_matrix(tt.jd()) * v;
    double ra = std::atan2(w.y(), w.x());
    if (ra < 0.0) ra += 6.283185307179586476925287;
    ra_date = astrometry::Angle::from_rad(ra);
    dec_date =
        astrometry::Angle::from_rad(std::asin(std::clamp(w.z(), -1.0, 1.0)));
}

void cip_xy(time::EpochTT tt, astrometry::Angle& X, astrometry::Angle& Y) {
    const Eigen::Matrix3d rnpb = bpn_matrix(tt.jd());
    X = astrometry::Angle::from_rad(rnpb(2, 0));
    Y = astrometry::Angle::from_rad(rnpb(2, 1));
}

math::Rotation<core::GCRF, core::CIRS> cip_rotation(time::EpochTT tt) {
    astrometry::Angle Xa, Ya;
    cip_xy(tt, Xa, Ya);
    const double X = Xa.to_rad(), Y = Ya.to_rad();
    const double s = cio_locator_rad(julian_centuries_tt(tt), X, Y);
    const double r2 = X * X + Y * Y;
    const double e = (r2 > 0.0) ? std::atan2(Y, X) : 0.0;
    const double d = std::atan(std::sqrt(r2 / (1.0 - r2)));
    return math::Rotation<core::GCRF, core::CIRS>::from_matrix_unchecked(
        Rz(-(e + s)) * Ry(d) * Rz(e));
}

astrometry::Angle earth_rotation_angle(time::EpochUT1 ut1) {
    const double jd = ut1.jd();
    const double tu = jd - 2451545.0;
    const double f = std::fmod(jd, 1.0);
    double era = D2PI * (f + 0.7790572732640 + 0.00273781191135448 * tu);
    era = std::fmod(era, D2PI);
    if (era < 0.0) era += D2PI;
    return astrometry::Angle::from_rad(era);
}

math::Rotation<core::CIRS, core::TIRS> era_rotation(time::EpochUT1 ut1) {
    return math::Rotation<core::CIRS, core::TIRS>::from_matrix_unchecked(
        Rz(earth_rotation_angle(ut1).to_rad()));
}

math::Rotation<core::TIRS, core::ITRF> polar_motion_rotation(
    time::EpochTT tt, const time::PolarMotion& pole) {
    const double x_rad = pole.x_arcsec * DAS2R, y_rad = pole.y_arcsec * DAS2R;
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

namespace astdyn::coordinates {

std::optional<SurfacePoint> shadow_point(
    physics::Distance xi, physics::Distance eta,
    const math::Direction<core::GCRF>& star_dir, time::EpochTT tt,
    time::EpochUT1 ut1, const Ellipsoid& E) {
    using math::Direction;
    using math::Vec3;

    // Fundamental-plane basis, built in GCRF and tagged as such.
    const Direction<GCRF> k = star_dir;
    const Direction<GCRF> i = Direction<GCRF>::from_xyz(-k.y(), k.x(), 0.0);
    const Direction<GCRF> j = k.cross(i);

    // Rotate the basis into ITRF, where the ellipsoid is defined.
    // The compiler enforces that this is the full W*R*Q chain.
    const auto C = gcrf_to_itrf(tt, ut1);
    const Direction<ITRF> ke = C * k, ie = C * i, je = C * j;

    // Scaling z by 1/(1-f) maps the ellipsoid onto a sphere of radius a.
    const double u = 1.0 / (1.0 - E.f());
    auto sc = [u](const Eigen::Vector3d& v) {
        return Eigen::Vector3d(v.x(), v.y(), u * v.z());
    };
    const Eigen::Vector3d Ks = sc(ke.eigen());
    const Eigen::Vector3d Q0 =
        xi.to_m() * sc(ie.eigen()) + eta.to_m() * sc(je.eigen());

    const double A = Ks.dot(Ks);
    const double B = 2.0 * Q0.dot(Ks);
    const double Cc = Q0.dot(Q0) - E.a_m() * E.a_m();
    const double disc = B * B - 4.0 * A * Cc;
    if (disc < 0.0 || A <= 0.0)
        return std::nullopt;  // the axis misses the Earth

    const double s = (-B + std::sqrt(disc)) / (2.0 * A);  // star-facing root
    const Vec3<ITRF> P = ie * xi.to_m() + je * eta.to_m() + ke * s;

    // Geocentric first -- that is what the geometry gives -- then an explicit,
    // ellipsoid-aware conversion. The type system forbids skipping this step.
    const auto phi_gc =
        GeocentricLatitude::from_angle(astrometry::Angle::from_rad(
            std::atan2(P.z_m(), std::hypot(P.x_m(), P.y_m()))));

    return SurfacePoint{
        E.to_geodetic(phi_gc),
        astrometry::Angle::from_rad(std::atan2(P.y_m(), P.x_m()))};
}

/// Rotation of the fundamental-plane axes from the J2000 (GCRS) equator to the
/// true equator of date, at the star's direction.
///
/// We compute (xi, eta) with north along the J2000 pole; the occelmnt format,
/// like its sub-star point "of date", wants them on the equator of date. The
/// two differ by the precession since J2000 seen at the star -- 0.14 deg in
/// 2026 for (316) Goberta -- and a point 0.9 Earth radii off the centre then
/// lands 14 km along the track: the chords came 1 s early with Occult4's own
/// orbit.
Eigen::Matrix2d fundamental_plane_j2000_to_date(time::EpochTT tt, double ra_rad,
                                                double dec_rad) {
    const Eigen::Vector3d s(std::cos(dec_rad) * std::cos(ra_rad),
                            std::cos(dec_rad) * std::sin(ra_rad),
                            std::sin(dec_rad));
    astrometry::Angle cip_x, cip_y;
    cip_xy(tt, cip_x, cip_y);
    const double x = cip_x.to_rad(), y = cip_y.to_rad();
    const Eigen::Vector3d pole_date(x, y, std::sqrt(1.0 - x * x - y * y));
    auto basis = [&s](const Eigen::Vector3d& pole) {
        const Eigen::Vector3d north = (pole - pole.dot(s) * s).normalized();
        return std::pair<Eigen::Vector3d, Eigen::Vector3d>{
            north.cross(s), north};  // east, north
    };
    const auto [east_j2000, north_j2000] = basis(Eigen::Vector3d::UnitZ());
    const auto [east_date, north_date] = basis(pole_date);
    Eigen::Matrix2d m;
    m << east_j2000.dot(east_date), north_j2000.dot(east_date),
        east_j2000.dot(north_date), north_j2000.dot(north_date);
    return m;
}

}  // namespace astdyn::coordinates

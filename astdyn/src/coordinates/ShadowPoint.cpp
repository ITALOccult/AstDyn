/**
 * @file ShadowPoint.cpp
 * @brief Where the shadow axis meets the Earth ellipsoid, and the rotation of
 *        the fundamental plane from the J2000 equator to the equator of date.
 */
#include "CelestialToTerrestrialConstants.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"

#include <cmath>
#include <utility>

namespace astdyn::coordinates {
namespace {

using core::GCRF;
using core::ITRF;
using math::Direction;
using math::Vec3;

/// Fundamental-plane axes (i east, j north, k to the star) in ITRF.
struct ItrfBasis {
    Direction<ITRF> i, j, k;
};

ItrfBasis fundamental_basis_itrf(const Direction<GCRF>& star_dir,
                                 time::EpochTT tt, time::EpochUT1 ut1) {
    // Fundamental-plane basis, built in GCRF and tagged as such.
    const Direction<GCRF> k = star_dir;
    const Direction<GCRF> i = Direction<GCRF>::from_xyz(-k.y(), k.x(), 0.0);
    const Direction<GCRF> j = k.cross(i);
    // Rotate the basis into ITRF, where the ellipsoid is defined.
    // The compiler enforces that this is the full W*R*Q chain.
    const auto C = gcrf_to_itrf(tt, ut1);
    return {C * i, C * j, C * k};
}

/// Larger root of A x^2 + B x + C; nothing without real roots.
std::optional<double> larger_root(double A, double B, double C) {
    const double disc = B * B - c2t::DISCRIMINANT_FACTOR * A * C;
    if (disc < 0.0 || A <= 0.0) return std::nullopt;
    return (-B + std::sqrt(disc)) / (2.0 * A);
}

/// Distance [m] along k from the fundamental plane to the star-facing
/// intersection with the ellipsoid; nothing when the axis misses the Earth.
std::optional<double> axis_distance_m(const ShadowAxis& axis,
                                      const ItrfBasis& basis,
                                      const Ellipsoid& E) {
    // Scaling z by 1/(1-f) maps the ellipsoid onto a sphere of radius a.
    const double u = 1.0 / (1.0 - E.f());
    auto sc = [u](const Eigen::Vector3d& v) {
        return Eigen::Vector3d(v.x(), v.y(), u * v.z());
    };
    const Eigen::Vector3d Ks = sc(basis.k.eigen());
    const Eigen::Vector3d Q0 = axis.xi.to_m() * sc(basis.i.eigen()) +
                               axis.eta.to_m() * sc(basis.j.eigen());
    // The larger root is the star-facing one.
    return larger_root(Ks.dot(Ks), 2.0 * Q0.dot(Ks),
                       Q0.dot(Q0) - E.a_m() * E.a_m());
}

/// Geocentric first -- that is what the geometry gives -- then an explicit,
/// ellipsoid-aware conversion. The type system forbids skipping this step.
SurfacePoint surface_point(const Vec3<ITRF>& P, const Ellipsoid& E) {
    const auto phi_gc =
        GeocentricLatitude::from_angle(astrometry::Angle::from_rad(
            std::atan2(P.z_m(), std::hypot(P.x_m(), P.y_m()))));
    return SurfacePoint{
        E.to_geodetic(phi_gc),
        astrometry::Angle::from_rad(std::atan2(P.y_m(), P.x_m()))};
}

/// East and north on the plane normal to @p s, north towards @p pole.
std::pair<Eigen::Vector3d, Eigen::Vector3d> east_north(
    const Eigen::Vector3d& s, const Eigen::Vector3d& pole) {
    const Eigen::Vector3d north = (pole - pole.dot(s) * s).normalized();
    return {north.cross(s), north};
}

/// Direction of the pole of date (CIP) in the GCRS.
static Eigen::Vector3d pole_of_date(time::EpochTT tt) {
    astrometry::Angle cip_x, cip_y;
    cip_xy(tt, cip_x, cip_y);
    const double x = cip_x.to_rad(), y = cip_y.to_rad();
    return {x, y, std::sqrt(1.0 - x * x - y * y)};
}

}  // namespace

std::optional<SurfacePoint> shadow_point(const ShadowAxis& axis,
                                         time::EpochTT tt, time::EpochUT1 ut1,
                                         const Ellipsoid& E) {
    const ItrfBasis basis = fundamental_basis_itrf(axis.star_dir, tt, ut1);
    const auto s = axis_distance_m(axis, basis, E);
    if (!s) return std::nullopt;  // the axis misses the Earth
    const Vec3<ITRF> P =
        basis.i * axis.xi.to_m() + basis.j * axis.eta.to_m() + basis.k * *s;
    return surface_point(P, E);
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
    const auto j2000 = east_north(s, Eigen::Vector3d::UnitZ());
    const auto date = east_north(s, pole_of_date(tt));
    Eigen::Matrix2d m;
    m << j2000.first.dot(date.first), j2000.second.dot(date.first),
        j2000.first.dot(date.second), j2000.second.dot(date.second);
    return m;
}

}  // namespace astdyn::coordinates

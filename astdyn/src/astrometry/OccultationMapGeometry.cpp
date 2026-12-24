#include "OccultationMapGeometry.hpp"

#include "OccultationMapperConstants.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>

namespace astdyn::astrometry::map_geometry {

namespace {

/// Position of the shadow axis on the fundamental plane, metres.
struct PlanePoint {
    double xi_m;
    double eta_m;
};

/// One coordinate of the shadow axis: value at the closest approach (m)
/// and its first three time derivatives.
struct AxisTerms {
    double at_ca_m;
    double rate;
    double accel;
    double jerk;
};

// The motion is NOT rectilinear: stopping at the linear term costs 6 km
// half an hour from the closest approach, 25 at one hour, 101 at two
// (event 820987 of 2026-07-27, whose shadow is 1.25 km wide). An observer
// placed on the ends of a straight track misses the event.
double polynomial_m(const AxisTerms& terms, double dts) {
    return terms.at_ca_m + terms.rate * dts +
           HALF * terms.accel * dts * dts +
           terms.jerk * dts * dts * dts / CUBIC_TERM_DIVISOR;
}

PlanePoint axis_point(const OccultationParameters& params, double dts) {
    const AxisTerms xi{params.xi_ca.to_m(), params.dxi_dt.to_ms(),
                       params.d2xi_dt2, params.d3xi_dt3};
    const AxisTerms eta{params.eta_ca.to_m(), params.deta_dt.to_ms(),
                        params.d2eta_dt2, params.d3eta_dt3};
    return {polynomial_m(xi, dts), polynomial_m(eta, dts)};
}

void displace_across_track(PlanePoint& point,
                           const OccultationParameters& params,
                           double offset_m) {
    const double vxi = params.dxi_dt.to_ms();
    const double veta = params.deta_dt.to_ms();
    const double v_norm = std::sqrt(vxi * vxi + veta * veta);
    if (!(v_norm > 0.0)) return;
    point.xi_m += offset_m * (-veta / v_norm);
    point.eta_m += offset_m * (vxi / v_norm);
}

/// Intersects the shadow axis with the WGS84 ellipsoid. TT drives
/// precession-nutation and UT1 the Earth rotation: distinct epoch types
/// make swapping them a compile error rather than a ~30 km one.
std::optional<GeoPoint> projected_on_earth(const PlanePoint& point,
                                           const SkyDirection& star,
                                           const time::EpochUTC& t) {
    const time::EpochTT tt = time::to_tt(t);
    const time::EpochUT1 ut1 = time::to_ut1(t);
    // The star direction is tagged GCRF, so shadow_point() can only
    // compose it with the full W*R*Q chain; ERA alone would not bind.
    const double a = star.ra.to_rad(), d = star.dec.to_rad();
    const auto star_dir = math::Direction<core::GCRF>::from_xyz(
        std::cos(d) * std::cos(a), std::cos(d) * std::sin(a), std::sin(d));
    const auto sp = coordinates::shadow_point(
        {physics::Distance::from_m(point.xi_m),
         physics::Distance::from_m(point.eta_m), star_dir},
        tt, ut1);
    if (!sp) return std::nullopt;
    return GeoPoint{sp->lat.angle(), sp->lon};
}

/// The shadow falls along the APPARENT star direction when it is known
/// (see OccultationParameters).
SkyDirection shadow_direction(const OccultationParameters& params,
                              const SkyDirection& star) {
    if (!params.has_apparent_star) return star;
    return {params.star_ra_apparent, params.star_dec_apparent};
}

}  // namespace

double earth_rotation_angle_rad(double mjd_utc) {
    const double dut1 = time::get_dut1(mjd_utc);
    const double jd_ut1 =
        time::mjd_to_jd(mjd_utc + dut1 / constants::SECONDS_PER_DAY);
    const double d = jd_ut1 - constants::JD2000;
    const double era = std::fmod(
        (ERA_AT_J2000_TURNS + ERA_TURNS_PER_UT1_DAY * d) * constants::TWO_PI,
        constants::TWO_PI);
    return (era < 0) ? era + constants::TWO_PI : era;
}

std::optional<GeoPoint> geopoint_at(const OccultationParameters& params,
                                    const SkyDirection& star,
                                    const AxisOffset& offset) {
    PlanePoint point = axis_point(params, offset.dt_from_ca.to_seconds());
    if (offset.offset_perp.to_m() != 0.0)
        displace_across_track(point, params, offset.offset_perp.to_m());
    const time::EpochUTC t = time::to_utc(params.t_ca) + offset.dt_from_ca;
    return projected_on_earth(point, shadow_direction(params, star), t);
}

std::optional<GeoPoint> displaced_geopoint_at(
    const OccultationParameters& params, const SkyDirection& star,
    const time::TimeDuration& dt_from_ca, const PlaneOffset& displacement) {
    PlanePoint point = axis_point(params, dt_from_ca.to_seconds());
    point.xi_m += displacement.xi.to_m();
    point.eta_m += displacement.eta.to_m();
    return projected_on_earth(point, shadow_direction(params, star),
                              time::to_utc(params.t_ca) + dt_from_ca);
}

}  // namespace astdyn::astrometry::map_geometry

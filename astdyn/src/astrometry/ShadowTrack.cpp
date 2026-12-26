/**
 * @file ShadowTrack.cpp
 * @brief Offsets across the shadow track and places on the ground.
 */
#include "astdyn/astrometry/ShadowTrack.hpp"
#include "astdyn/astrometry/ShadowTrackConstants.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>
#include <functional>

namespace astdyn::astrometry::shadow_track {

namespace {

using coordinates::Ellipsoid;

Eigen::Vector3d unit_vector(const coordinates::EquatorOfDatePlace& place) {
    const double ra_rad = place.ra.to_rad(), dec_rad = place.dec.to_rad();
    return {std::cos(dec_rad) * std::cos(ra_rad),
            std::cos(dec_rad) * std::sin(ra_rad), std::sin(dec_rad)};
}

/// The ICRS direction whose place of date is @p of_date. Precession and
/// nutation are nearly a fixed rotation over the sky, so correcting by the
/// residual converges.
coordinates::EquatorOfDatePlace icrs_place(
    time::EpochTT tt, const coordinates::EquatorOfDatePlace& of_date) {
    auto icrs = of_date;
    for (int i = 0; i < DIRECTION_ITERATIONS; ++i) {
        const auto place = coordinates::apparent_place(tt, icrs.ra, icrs.dec);
        const double ra_gap_rad = std::remainder(
            of_date.ra.to_rad() - place.ra.to_rad(), constants::TWO_PI);
        icrs.ra = Angle::from_rad(icrs.ra.to_rad() + ra_gap_rad);
        icrs.dec = Angle::from_rad(icrs.dec.to_rad() + of_date.dec.to_rad() -
                                   place.dec.to_rad());
    }
    return icrs;
}

/// Axes of the fundamental plane on the J2000 equator, as in shadow_point().
Eigen::Vector2d plane_coordinates(const Eigen::Vector3d& star,
                                  const Eigen::Vector3d& point) {
    const Eigen::Vector3d east =
        Eigen::Vector3d(-star.y(), star.x(), 0.0).normalized();
    return {point.dot(east), point.dot(star.cross(east))};
}

Eigen::Vector3d site_vertical(const Site& site) {
    return unit_vector({site.longitude, site.latitude});
}

/// Geocentric position of a site, Earth-fixed axes [m].
Eigen::Vector3d site_position_m(const Site& site) {
    const Ellipsoid earth = Ellipsoid::wgs84();
    const Eigen::Vector3d up = site_vertical(site);
    const double normal_m =
        earth.a_m() / std::sqrt(1.0 - earth.e2() * up.z() * up.z());
    return (normal_m + site.height_m) * up -
           Eigen::Vector3d::UnitZ() * normal_m * earth.e2() * up.z();
}

/// Position or direction from Earth-fixed to celestial axes.
Eigen::Vector3d to_celestial(const Eigen::Vector3d& itrf, time::EpochUTC utc) {
    const auto rotation =
        coordinates::gcrf_to_itrf(time::to_tt(utc), time::to_ut1(utc));
    return rotation.matrix().transpose() * itrf;
}

/// The ellipsoid raised by @p height_m: within a few metres of the surface at
/// that height, far below the kilometre that matters for a chord.
Ellipsoid raised_ellipsoid(double height_m) {
    const Ellipsoid earth = Ellipsoid::wgs84();
    return {earth.a_m() + height_m, earth.f()};
}

using LongitudeGap = std::function<std::optional<double>(double)>;

struct HourInterval {
    double first_h;
    double last_h;
};

/// True when the longitude passes through the wanted one, not when it wraps
/// round the opposite meridian.
bool is_crossing(const std::optional<double>& before_deg,
                 const std::optional<double>& after_deg) {
    if (!before_deg || !after_deg) return false;
    return *before_deg * *after_deg <= 0.0 &&
           std::abs(*before_deg - *after_deg) < MAX_LONGITUDE_GAP_DEG;
}

double refined_crossing_h(const LongitudeGap& gap_deg, HourInterval interval) {
    const double first_deg = gap_deg(interval.first_h).value_or(0.0);
    for (int i = 0; i < BISECTION_STEPS; ++i) {
        const double middle_h = (interval.first_h + interval.last_h) / 2.0;
        const bool is_before =
            gap_deg(middle_h).value_or(0.0) * first_deg > 0.0;
        (is_before ? interval.first_h : interval.last_h) = middle_h;
    }
    return (interval.first_h + interval.last_h) / 2.0;
}

/// Hours from the approach of step @p i of the search of a meridian.
double meridian_step_h(int i) {
    const double step_h = 2.0 * SEARCH_HALF_WINDOW_H / MERIDIAN_STEPS;
    return -SEARCH_HALF_WINDOW_H + i * step_h;
}

}  // namespace

ShadowAxisMotion::ShadowAxisMotion(const BesselianElements& elements)
    : elements_(elements) {
    const time::EpochTT tt = time::to_tt(elements.reference);
    const auto icrs =
        icrs_place(tt, {elements.star_ra_of_date, elements.star_dec_of_date});
    star_icrf_ = unit_vector(icrs);
    plane_to_date_ = coordinates::fundamental_plane_j2000_to_date(
        tt, icrs.ra.to_rad(), icrs.dec.to_rad());
}

time::EpochUTC ShadowAxisMotion::epoch_at(double hours) const {
    return time::EpochUTC::from_mjd(elements_.reference.mjd() +
                                    hours / HOURS_PER_DAY);
}

Eigen::Vector2d ShadowAxisMotion::axis_km(double hours) const {
    const BesselianMotion& motion = elements_.motion;
    const Eigen::Vector2d axis_radii =
        motion.position +
        hours * (motion.rate + hours * (motion.second + hours * motion.third));
    return axis_radii * constants::R_EARTH_EQUATORIAL;
}

Eigen::Vector2d ShadowAxisMotion::left_of_motion(double hours) const {
    const BesselianMotion& motion = elements_.motion;
    const Eigen::Vector2d velocity =
        motion.rate + hours * (2.0 * motion.second +
                               CUBIC_RATE_FACTOR * hours * motion.third);
    return Eigen::Vector2d(-velocity.y(), velocity.x()).normalized();
}

std::optional<Site> ShadowTrack::ground_point(const TrackLine& line,
                                              double hours) const {
    const Eigen::Vector2d of_date_km =
        axis_km(hours) + line.cross_track_km * left_of_motion(hours);
    // The matrix is a rotation, so its transpose goes back to J2000.
    const Eigen::Vector2d plane_m =
        plane_to_date_.transpose() * of_date_km * METRES_PER_KM;
    const time::EpochUTC utc = epoch_at(hours);
    const auto point = coordinates::shadow_point(
        {physics::Distance::from_m(plane_m.x()),
         physics::Distance::from_m(plane_m.y()),
         math::Direction<core::GCRF>::from_xyz(star_icrf_.x(), star_icrf_.y(),
                                               star_icrf_.z())},
        time::to_tt(utc), time::to_ut1(utc), raised_ellipsoid(line.height_m));
    if (!point) return std::nullopt;
    return Site{point->lat.angle(), point->lon, line.height_m};
}

std::optional<double> ShadowTrack::longitude_gap_deg(const TrackLine& line,
                                                     Angle longitude,
                                                     double hours) const {
    const auto site = ground_point(line, hours);
    if (!site) return std::nullopt;
    return std::remainder(site->longitude.to_deg() - longitude.to_deg(),
                          FULL_TURN_DEG);
}

std::optional<MeridianCrossing> ShadowTrack::crossing(const TrackLine& line,
                                                      Angle longitude) const {
    const auto gap_at = [&](double h) {
        return longitude_gap_deg(line, longitude, h);
    };
    auto before_deg = gap_at(meridian_step_h(0));
    for (int i = 1; i <= MERIDIAN_STEPS; ++i) {
        const auto after_deg = gap_at(meridian_step_h(i));
        if (is_crossing(before_deg, after_deg)) {
            const double hours = refined_crossing_h(
                gap_at, {meridian_step_h(i - 1), meridian_step_h(i)});
            return MeridianCrossing{*ground_point(line, hours), hours};
        }
        before_deg = after_deg;
    }
    return std::nullopt;
}

Eigen::Vector2d ShadowAxisMotion::site_offset_km(const Site& site,
                                                 double hours) const {
    const Eigen::Vector3d position_m =
        to_celestial(site_position_m(site), epoch_at(hours));
    const Eigen::Vector2d of_date_m =
        plane_to_date_ * plane_coordinates(star_icrf_, position_m);
    return of_date_m / METRES_PER_KM - axis_km(hours);
}

SitePass ShadowTrack::site_pass(const Site& site) const {
    SitePass pass;
    Eigen::Vector2d offset_km = site_offset_km(site, 0.0);
    Eigen::Vector2d velocity_km_h = Eigen::Vector2d::Zero();
    for (int i = 0; i < SITE_ITERATIONS; ++i) {
        velocity_km_h =
            (site_offset_km(site, pass.hours + VELOCITY_STEP_H) - offset_km) /
            VELOCITY_STEP_H;
        pass.hours -=
            offset_km.dot(velocity_km_h) / velocity_km_h.squaredNorm();
        offset_km = site_offset_km(site, pass.hours);
    }
    // The site moves backwards relative to the shadow: left of the shadow's
    // motion is right of the site's.
    const Eigen::Vector2d left =
        Eigen::Vector2d(velocity_km_h.y(), -velocity_km_h.x()).normalized();
    pass.cross_track_km = offset_km.dot(left);
    const Eigen::Vector3d up =
        to_celestial(site_vertical(site), epoch_at(pass.hours));
    pass.star_altitude_deg =
        std::asin(up.dot(star_icrf_)) * constants::RAD_TO_DEG;
    return pass;
}

}  // namespace astdyn::astrometry::shadow_track

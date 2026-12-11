#include "OccultationSunlight.hpp"

#include "OccultationMapGeometry.hpp"
#include "OccultationMapperConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace astdyn::astrometry::sunlight {

namespace {

/// Low-precision Sun (Astronomical Almanac, about 0.01 deg): plenty for a
/// twilight cut, and it needs no ephemeris file.
Eigen::Vector3d analytic_sun_direction(const time::EpochTDB& t) {
    const double days = time::mjd_to_jd(t.mjd()) - constants::JD2000;
    const double mean_longitude_deg =
        MEAN_LONGITUDE_DEG + MEAN_LONGITUDE_RATE_DEG_DAY * days;
    const double mean_anomaly_rad =
        (MEAN_ANOMALY_DEG + MEAN_ANOMALY_RATE_DEG_DAY * days) *
        constants::DEG_TO_RAD;
    const double longitude_rad =
        (mean_longitude_deg +
         EQUATION_OF_CENTRE_1_DEG * std::sin(mean_anomaly_rad) +
         EQUATION_OF_CENTRE_2_DEG * std::sin(2.0 * mean_anomaly_rad)) *
        constants::DEG_TO_RAD;
    const double obliquity_rad =
        (OBLIQUITY_DEG - OBLIQUITY_RATE_DEG_DAY * days) * constants::DEG_TO_RAD;
    return {std::cos(longitude_rad),
            std::cos(obliquity_rad) * std::sin(longitude_rad),
            std::sin(obliquity_rad) * std::sin(longitude_rad)};
}

double wrapped_longitude_rad(double lon) {
    while (lon > constants::PI) lon -= constants::TWO_PI;
    while (lon <= -constants::PI) lon += constants::TWO_PI;
    return lon;
}

/// Both terminator longitudes at latitude @p phi, if the terminator
/// reaches it.
void add_terminator_crossings(std::vector<GeoPoint>& points, double phi,
                              const Eigen::Vector3d& sun, double era_rad) {
    const double radius = std::sqrt(sun.x() * sun.x() + sun.y() * sun.y());
    const double cos_val = -sun.z() * std::tan(phi) / radius;
    if (!(std::abs(cos_val) <= 1.0)) return;
    const double d_theta = std::acos(cos_val);
    const double alpha = std::atan2(sun.y(), sun.x());
    for (double sign : {1.0, -1.0}) {
        const double lon = wrapped_longitude_rad(alpha + sign * d_theta -
                                                 era_rad);
        points.push_back({Angle::from_rad(phi), Angle::from_rad(lon)});
    }
}

bool is_west_or_south_of(const GeoPoint& a, const GeoPoint& b) {
    if (std::abs(a.lon.to_deg() - b.lon.to_deg()) < SAME_LONGITUDE_DEG)
        return a.lat.to_deg() < b.lat.to_deg();
    return a.lon.to_deg() < b.lon.to_deg();
}

/// Altitudes seen from the centre line @p dt_s from the closest approach.
struct PathSample {
    GeoPoint point;
    double star_alt_deg;
    double sun_alt_deg;
};

std::optional<PathSample> sample_at(const OccultationParameters& params,
                                    const SkyDirection& star,
                                    const PlanetaryEphemerisPtr& ephem,
                                    double dt_s) {
    const auto dt = time::TimeDuration::from_seconds(dt_s);
    const auto pt = map_geometry::geopoint_at(
        params, star, {dt, physics::Distance::zero()});
    if (!pt) return std::nullopt;
    const double era_rad = map_geometry::earth_rotation_angle_rad(
        (time::to_utc(params.t_ca) + dt).mjd());
    const Eigen::Vector3d zenith =
        unit_vector(pt->lon.to_rad() + era_rad, pt->lat.to_rad());
    const Eigen::Vector3d star_dir =
        unit_vector(star.ra.to_rad(), star.dec.to_rad());
    return PathSample{
        *pt, altitude_deg(zenith, star_dir),
        altitude_deg(zenith, sun_direction(ephem, params.t_ca + dt))};
}

}  // namespace

PathVisibility darkest_visible_point(const OccultationParameters& params,
                                     const SkyDirection& star,
                                     const PlanetaryEphemerisPtr& ephem,
                                     const VisibilityLimits& limits) {
    PathVisibility result;
    for (double dt_s = -limits.half_window_s; dt_s <= limits.half_window_s;
         dt_s += limits.step_s) {
        const auto sample = sample_at(params, star, ephem, dt_s);
        if (!sample || sample->star_alt_deg < limits.min_star_altitude_deg ||
            sample->sun_alt_deg >= result.darkest_sun_altitude_deg)
            continue;
        result = {sample->sun_alt_deg <= limits.max_sun_altitude_deg,
                  sample->sun_alt_deg, sample->star_alt_deg, sample->point};
    }
    return result;
}

Eigen::Vector3d unit_vector(double lon_rad, double lat_rad) {
    return {std::cos(lat_rad) * std::cos(lon_rad),
            std::cos(lat_rad) * std::sin(lon_rad), std::sin(lat_rad)};
}

double altitude_deg(const Eigen::Vector3d& zenith,
                    const Eigen::Vector3d& direction) {
    return std::asin(std::clamp(zenith.dot(direction), -1.0, 1.0)) *
           constants::RAD_TO_DEG;
}

Eigen::Vector3d sun_direction(const PlanetaryEphemerisPtr& ephem,
                              const time::EpochTDB& t) {
    if (!ephem) return analytic_sun_direction(t);
    const auto sun = ephem->getState(ephemeris::CelestialBody::SUN, t);
    const auto earth = ephem->getState(ephemeris::CelestialBody::EARTH, t);
    return (sun.position.to_eigen_si() - earth.position.to_eigen_si())
        .normalized();
}

std::vector<GeoPoint> terminator_points(const time::EpochTDB& t,
                                        const PlanetaryEphemerisPtr& ephem) {
    // Without an ephemeris a default gateway is asked, as in v3.1.1.
    const Eigen::Vector3d sun = sun_direction(
        ephem ? ephem : std::make_shared<ephemeris::PlanetaryEphemeris>(), t);
    // The TDB MJD is read as UTC, as v3.1.1 did: a minute at most.
    const double era_rad = map_geometry::earth_rotation_angle_rad(t.mjd());
    std::vector<GeoPoint> points;
    for (int lat = SOUTH_POLE_LAT_DEG; lat <= NORTH_POLE_LAT_DEG; ++lat)
        add_terminator_crossings(points, lat * constants::DEG_TO_RAD, sun,
                                 era_rad);
    std::sort(points.begin(), points.end(), is_west_or_south_of);
    return points;
}

}  // namespace astdyn::astrometry::sunlight

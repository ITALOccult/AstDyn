#include "OccultationTrack.hpp"

#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/math/CosSin.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <Eigen/Core>

namespace astdyn::astrometry::occultation {

namespace {

/// A point of the Earth under the shadow axis.
struct TrackPoint {
    double lat_deg;
    double lon_deg;
    double star_alt_deg;
    bool is_on_earth;
};

/// Seconds from the closest approach at which the shadow enters and leaves
/// the Earth's disc.
struct CrossingInterval {
    double t_in_s;
    double t_out_s;
};

double earth_rotation_deg(double t_sec) {
    return constants::EARTH_ROTATION_DEG_PER_HOUR * t_sec /
           constants::SECONDS_PER_HOUR;
}

/// The track point under @p on_plane, the point of the Earth's surface
/// (radius 1) on the axes east, north and towards the star.
TrackPoint point_below(const Eigen::Vector3d& on_plane,
                       const OccultationParameters& params, double t_sec) {
    const double eta = on_plane.y(), zeta = on_plane.z();
    const auto dec = math::cos_sin(params.substar_lat.to_rad());
    const double z = eta * dec.cos + zeta * dec.sin;
    return {std::atan2(
                z, std::hypot(on_plane.x(), -eta * dec.sin + zeta * dec.cos)) *
                constants::RAD_TO_DEG,
            params.substar_lon.to_deg() +
                std::atan2(on_plane.x(), -eta * dec.sin + zeta * dec.cos) *
                    constants::RAD_TO_DEG -
                earth_rotation_deg(t_sec),
            std::asin(zeta) * constants::RAD_TO_DEG, true};
}

TrackPoint point_on_track(const OccultationParameters& params, double t_sec) {
    const double xi = (params.xi_ca.to_m() + params.dxi_dt.to_ms() * t_sec) /
                      EARTH_EQUATORIAL_RADIUS_M;
    const double eta = (params.eta_ca.to_m() + params.deta_dt.to_ms() * t_sec) /
                       EARTH_EQUATORIAL_RADIUS_M;
    const double r2 = xi * xi + eta * eta;
    if (r2 >= 1.0) return {0.0, 0.0, OFF_EARTH_STAR_ALTITUDE_DEG, false};
    return point_below({xi, eta, std::sqrt(1.0 - r2)}, params, t_sec);
}

double sun_altitude_deg(const OccultationParameters& params,
                        const TrackPoint& p, double t_sec) {
    const double sun_lat_rad = params.subsolar_lat.to_rad();
    const double sun_lon_deg =
        params.subsolar_lon.to_deg() - earth_rotation_deg(t_sec);
    const double lat_rad = p.lat_deg * constants::DEG_TO_RAD;
    const double sin_alt =
        std::sin(lat_rad) * std::sin(sun_lat_rad) +
        std::cos(lat_rad) * std::cos(sun_lat_rad) *
            std::cos((p.lon_deg - sun_lon_deg) * constants::DEG_TO_RAD);
    return std::asin(std::clamp(sin_alt, -1.0, 1.0)) * constants::RAD_TO_DEG;
}

std::optional<CrossingInterval> earth_crossing(
    const OccultationParameters& params) {
    const double speed2 = std::pow(params.dxi_dt.to_ms(), 2) +
                          std::pow(params.deta_dt.to_ms(), 2);
    if (speed2 <= 0.0) return std::nullopt;
    const double b = params.xi_ca.to_m() * params.dxi_dt.to_ms() +
                     params.eta_ca.to_m() * params.deta_dt.to_ms();
    const double c = std::pow(params.xi_ca.to_m(), 2) +
                     std::pow(params.eta_ca.to_m(), 2) -
                     EARTH_EQUATORIAL_RADIUS_M * EARTH_EQUATORIAL_RADIUS_M;
    const double disc = b * b - speed2 * c;
    if (disc <= 0.0) return std::nullopt;  // the shadow misses the Earth
    return CrossingInterval{(-b - std::sqrt(disc)) / speed2,
                            (-b + std::sqrt(disc)) / speed2};
}

bool is_point_observable(const OccultationParameters& params, double t_sec,
                         const ObservabilityLimits& limits) {
    const auto p = point_on_track(params, t_sec);
    return p.is_on_earth && p.star_alt_deg >= limits.min_star_alt_deg &&
           sun_altitude_deg(params, p, t_sec) <= limits.max_sun_alt_deg;
}

}  // namespace

bool is_track_observable(const OccultationParameters& params,
                         const ObservabilityLimits& limits) {
    const auto crossing = earth_crossing(params);
    if (!crossing) return false;
    const double span_s = crossing->t_out_s - crossing->t_in_s;
    for (int k = 1; k < TRACK_SAMPLES; ++k) {
        const double t_sec = crossing->t_in_s + span_s * k / TRACK_SAMPLES;
        if (is_point_observable(params, t_sec, limits)) return true;
    }
    return false;
}

}  // namespace astdyn::astrometry::occultation

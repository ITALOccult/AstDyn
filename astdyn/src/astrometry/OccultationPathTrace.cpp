#include "OccultationMapGeometry.hpp"

#include "OccultationMapperConstants.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

namespace astdyn::astrometry::map_geometry {

namespace {

bool is_marker_time(double secs) {
    return !(std::abs(secs) > CLOSEST_APPROACH_TOLERANCE_S) ||
           static_cast<int>(std::abs(secs) + HALF) % MARKER_INTERVAL_S == 0;
}

/// Hours and minutes of a day.
struct ClockTime {
    int hour = 0;
    int minute = 0;
};

ClockTime clock_time(double fraction_of_day) {
    return {
        static_cast<int>(static_cast<size_t>(fraction_of_day * HOURS_PER_DAY) %
                         HOURS_PER_CLOCK),
        static_cast<int>(
            static_cast<size_t>(fraction_of_day * MINUTES_PER_DAY) %
            MINUTES_PER_HOUR)};
}

std::string clock_label(const time::EpochUTC& t) {
    const auto [year, month, day, fraction] = time::mjd_to_calendar(t.mjd());
    const ClockTime clock = clock_time(fraction);
    std::stringstream label;
    label << std::setfill('0') << std::setw(2) << clock.hour << ":"
          << std::setw(2) << clock.minute;
    return label.str();
}

/// Time markers every whole minute (and at the closest approach).
void add_time_marker(OccultationPath& path, const GeoPoint& point,
                     const time::TimeDuration& dt_from_ca,
                     const time::EpochUTC& tca_utc) {
    if (!is_marker_time(std::round(dt_from_ca.to_seconds()))) return;
    path.markers.push_back({point, clock_label(tca_utc + dt_from_ca)});
}

void add_if_on_earth(std::vector<GeoPoint>& line,
                     const std::optional<GeoPoint>& point) {
    if (point) line.push_back(*point);
}

/// Shadow limits at +/- half the diameter, 1-sigma limits beyond them.
void add_limits(OccultationPath& path, const OccultationParameters& params,
                const SkyDirection& star, const time::TimeDuration& dt) {
    const double w2 = path.shadow_width.to_m() / 2.0;
    const double sigma = params.cross_track_uncertainty.to_m();
    const auto at = [&](double offset_m) {
        return geopoint_at(params, star,
                           {dt, physics::Distance::from_m(offset_m)});
    };
    add_if_on_earth(path.shadow_north, at(-w2));
    add_if_on_earth(path.shadow_south, at(w2));
    add_if_on_earth(path.sigma1_north, at(-(w2 + sigma)));
    add_if_on_earth(path.sigma1_south, at(w2 + sigma));
}

/// @p edge moved @p outward_m along @p normal.
PlaneOffset widened(const PlaneOffset& edge, const Eigen::Vector2d& normal,
                    double outward_m) {
    return {physics::Distance::from_m(edge.xi.to_m() +
                                      outward_m * normal.x()),
            physics::Distance::from_m(edge.eta.to_m() +
                                      outward_m * normal.y())};
}

/// Limits of a real silhouette. As for the circle, "north" is the side to
/// the right of the motion.
void add_silhouette_limits(OccultationPath& path,
                           const OccultationParameters& params,
                           const PathRequest& request,
                           const time::TimeDuration& dt) {
    const ShadowLimits limits = request.limits_at(dt);
    const double sigma = params.cross_track_uncertainty.to_m();
    const auto at = [&](const PlaneOffset& offset) {
        return displaced_geopoint_at(params, request.star, dt, offset);
    };
    add_if_on_earth(path.shadow_north, at(limits.right));
    add_if_on_earth(path.shadow_south, at(limits.left));
    add_if_on_earth(path.sigma1_north,
                    at(widened(limits.right, limits.left_normal, -sigma)));
    add_if_on_earth(path.sigma1_south,
                    at(widened(limits.left, limits.left_normal, sigma)));
}

}  // namespace

}  // namespace astdyn::astrometry::map_geometry

namespace astdyn::astrometry::map_geometry {

OccultationPath traced_path(const OccultationParameters& params,
                            const PathRequest& request) {
    OccultationPath path;
    path.tca = params.t_ca;
    path.shadow_width = request.asteroid_diameter;
    const time::TimeDuration dt =
        request.duration / static_cast<double>(PATH_STEPS);
    for (int i = -PATH_STEPS / 2; i <= PATH_STEPS / 2; ++i) {
        const time::TimeDuration dt_step = dt * static_cast<double>(i);
        const auto centre = geopoint_at(params, request.star,
                                        {dt_step, physics::Distance::zero()});
        if (centre) {
            path.center_line.push_back(*centre);
            add_time_marker(path, *centre, dt_step, request.tca_utc);
        }
        if (request.limits_at)
            add_silhouette_limits(path, params, request, dt_step);
        else
            add_limits(path, params, request.star, dt_step);
    }
    return path;
}

}  // namespace astdyn::astrometry::map_geometry

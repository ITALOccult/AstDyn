#include "ShapeConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/shape/ShapeShadow.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::shape {

namespace {

using astrometry::OccultationParameters;

/// Value, rate, second and third derivative of the shadow axis, metres.
struct AxisMotion {
    Eigen::Vector2d position;
    Eigen::Vector2d rate;
    Eigen::Vector2d second;
    Eigen::Vector2d third;
};

AxisMotion axis_motion(const OccultationParameters& params) {
    return {{params.xi_ca.to_m(), params.eta_ca.to_m()},
            {params.dxi_dt.to_ms(), params.deta_dt.to_ms()},
            {params.d2xi_dt2, params.d2eta_dt2},
            {params.d3xi_dt3, params.d3eta_dt3}};
}

Eigen::Vector2d centre_km(const AxisMotion& motion, double t) {
    return (motion.position + motion.rate * t + HALF * motion.second * t * t) /
           constants::METERS_PER_KM;
}

/// Velocity on the plane of the ground under @p centre, carried by the
/// Earth rotation. Beside the Earth: that of the nearest limb.
Eigen::Vector2d ground_drift_km_s(const Eigen::Vector2d& centre,
                                  double substar_latitude_rad) {
    const double depth_km =
        std::sqrt(std::max(0.0, EARTH_EQUATORIAL_RADIUS_KM *
                                        EARTH_EQUATORIAL_RADIUS_KM -
                                    centre.squaredNorm()));
    return EARTH_ROTATION_RAD_S *
           Eigen::Vector2d(depth_km * std::cos(substar_latitude_rad) -
                               centre.y() * std::sin(substar_latitude_rad),
                           centre.x() * std::sin(substar_latitude_rad));
}

}  // namespace

Eigen::Vector2d ground_velocity_km_s(const OccultationParameters& params,
                                     double seconds_from_ca) {
    const AxisMotion motion = axis_motion(params);
    const double t = seconds_from_ca;
    const Eigen::Vector2d shadow_km_s =
        (motion.rate + motion.second * t + HALF * motion.third * t * t) /
        constants::METERS_PER_KM;
    return shadow_km_s - ground_drift_km_s(centre_km(motion, t),
                                           params.substar_lat.to_rad());
}

double earth_crossing_s(const OccultationParameters& params) {
    const double miss_km =
        params.impact_parameter.to_m() / constants::METERS_PER_KM;
    const double half_chord_km =
        std::sqrt(std::max(0.0, EARTH_EQUATORIAL_RADIUS_KM *
                                        EARTH_EQUATORIAL_RADIUS_KM -
                                    miss_km * miss_km));
    const double speed_km_s =
        axis_motion(params).rate.norm() / constants::METERS_PER_KM;
    return speed_km_s > 0.0 ? 2.0 * half_chord_km / speed_km_s : 0.0;
}

Viewpoint viewpoint_at(const ShapeEvent& event, double seconds_from_ca) {
    const double light_time_s = event.params.geocentric_distance.to_m() /
                                constants::METERS_PER_KM / constants::C_LIGHT;
    const double days =
        (seconds_from_ca - light_time_s) / constants::SECONDS_PER_DAY;
    return {event.star, time::to_utc(event.params.t_ca).jd() + days};
}

}  // namespace astdyn::shape

/**
 * @file ResidualGeometry.cpp
 * @brief Light time and topocentric geometry of a computed observation.
 */

#include "ResidualGeometry.hpp"

#include "ResidualsConstants.hpp"

namespace astdyn::orbit_determination {

using GcrfPosition = math::Vector3<core::GCRF, physics::Distance>;

double light_time_s(const GcrfPosition& object, const GcrfPosition& observer) {
    GcrfPosition rho_vec = object - observer;
    double rho_m = rho_vec.norm().to_m();
    double c_ms = physics::SpeedOfLight::to_ms();
    return rho_m / c_ms;
}

GcrfPosition emitted_position(
    const LightTimeGeometry& geometry,
    const ephemeris::PlanetaryEphemeris& sun_ephemeris,
    time::TimeDuration tau) {
    const Eigen::Vector3d vrel_si = geometry.object.velocity.to_eigen_si();
    const auto t_emit =
        time::EpochTDB::from_mjd(geometry.t_obs.mjd() - tau.to_days());
    const Eigen::Vector3d sun_motion =
        sun_ephemeris.getSunBarycentricPosition(t_emit).to_eigen_si() -
        geometry.sun_at_obs;
    Eigen::Vector3d pos_corr_si = geometry.object.position.to_eigen_si() -
                                  (vrel_si * tau.to_seconds()) + sun_motion;
    return GcrfPosition::from_si(pos_corr_si.x(), pos_corr_si.y(),
                                 pos_corr_si.z());
}

Topocentric topocentric_of(const GcrfPlace& object, const GcrfPlace& observer) {
    GcrfPosition rho_vec = object.position - observer.position;
    double range_m = rho_vec.norm().to_m();
    if (range_m < residuals_constants::MIN_RANGE_M)
        range_m = residuals_constants::MIN_RANGE_M;
    auto direction = GcrfPosition::from_si(rho_vec.x_si() / range_m,
                                           rho_vec.y_si() / range_m,
                                           rho_vec.z_si() / range_m);
    math::Vector3<core::GCRF, physics::Velocity> rho_dot =
        object.velocity - observer.velocity;
    double range_rate_ms = rho_dot.to_eigen_si().dot(direction.to_eigen_si());
    return {direction.to_eigen_si(), range_m, range_rate_ms};
}

}  // namespace astdyn::orbit_determination

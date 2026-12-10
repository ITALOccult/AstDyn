/**
 * @file ResidualGeometry.hpp
 * @brief Light time and topocentric geometry of a computed observation
 *        (internal).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_GEOMETRY_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_GEOMETRY_HPP

#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination {

/// What the light-time iteration needs besides the light time itself.
struct LightTimeGeometry {
    GcrfPlace object;
    math::Vector3<core::GCRF, physics::Distance> observer_position;
    time::EpochTDB t_obs;
    Eigen::Vector3d sun_at_obs;  ///< Sun barycentric position at t_obs [m]
};

/// Observer -> object unit vector, distance and range rate.
struct Topocentric {
    Eigen::Vector3d direction;
    double range_m;
    double range_rate_ms;
};

/** @brief Light travel time from object to observer [s]. */
double light_time_s(
    const math::Vector3<core::GCRF, physics::Distance>& object,
    const math::Vector3<core::GCRF, physics::Distance>& observer);

/**
 * @brief Object position at the emission time t_obs - tau, corrected for
 *        the Sun's barycentric motion meanwhile.
 */
math::Vector3<core::GCRF, physics::Distance> emitted_position(
    const LightTimeGeometry& geometry,
    const ephemeris::PlanetaryEphemeris& sun_ephemeris, time::TimeDuration tau);

/** @brief Topocentric direction, range and range rate. */
Topocentric topocentric_of(const GcrfPlace& object, const GcrfPlace& observer);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_GEOMETRY_HPP

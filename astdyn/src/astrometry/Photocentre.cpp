/**
 * @file Photocentre.cpp
 * @brief Offset of the centre of light of an asteroid from its centre.
 */
#include "astdyn/astrometry/Photocentre.hpp"

#include <cmath>

namespace astdyn::astrometry {

Eigen::Vector3d photocentre_offset_m(
    const Eigen::Vector3d& object_from_observer_m,
    const Eigen::Vector3d& sun_from_observer_m, double radius_m) {
    const Eigen::Vector3d sight = object_from_observer_m.normalized();
    const Eigen::Vector3d to_sun =
        (sun_from_observer_m - object_from_observer_m).normalized();
    const Eigen::Vector3d sunward = to_sun - to_sun.dot(sight) * sight;
    const double sin_phase = sunward.norm();
    if (sin_phase == 0.0) return Eigen::Vector3d::Zero();
    const double half_phase_rad =
        std::atan2(sin_phase, -to_sun.dot(sight)) / 2.0;
    return LOMMEL_SEELIGER_OFFSET * radius_m * std::sin(half_phase_rad) *
           sunward / sin_phase;
}

}  // namespace astdyn::astrometry

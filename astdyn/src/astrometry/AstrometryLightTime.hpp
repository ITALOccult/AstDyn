#pragma once
/// Heliocentric asteroid position at the emission time of the light seen
/// by an observer.

#include <Eigen/Dense>
#include <memory>

#include "astdyn/astrometry/Astrometry.hpp"

namespace astdyn::astrometry::light_time {

/// Orbit, epochs and heliocentric ecliptic observer position [m].
struct LightTimeRequest {
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& initial;
    ObservationEpochs epochs;
    Eigen::Vector3d observer_helio_ecl_m;
};

/// Heliocentric ecliptic position [m] of the asteroid when the light left
/// it, measured from where the Sun was then.
Eigen::Vector3d light_time_corrected_position(
    const LightTimeRequest& request, const AstDynConfig& cfg,
    const std::shared_ptr<ephemeris::DE441Provider>& de441);

}  // namespace astdyn::astrometry::light_time

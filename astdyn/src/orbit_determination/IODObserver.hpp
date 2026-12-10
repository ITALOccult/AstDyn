#pragma once
/// Observer position and line of sight shared by the initial orbit
/// determination methods.

#include <Eigen/Dense>

#include "astdyn/astrometry/sky_types.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/observations/Observation.hpp"

namespace astdyn::orbit_determination::iod {

using ObserverPosition = math::Vector3<core::GCRF, physics::Distance>;

/// Earth position at the observation epoch plus the observatory
/// displacement from the geocentre, when the observatory is known.
ObserverPosition observer_position(
    const ephemeris::PlanetaryEphemeris& ephemeris,
    const observations::OpticalObservation& obs);

/// Unit vector toward right ascension and declination.
Eigen::Vector3d line_of_sight(astrometry::RightAscension ra,
                              astrometry::Declination dec);

}  // namespace astdyn::orbit_determination::iod

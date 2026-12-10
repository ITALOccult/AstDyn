#pragma once
/// Two-body position of a perturber on its tabulated elements.

#include <Eigen/Dense>

#include "astdyn/ephemeris/AsteroidPerturbations.hpp"

namespace astdyn::ephemeris {

/// Heliocentric position at t, ecliptic J2000.
math::Vector3<core::ECLIPJ2000, physics::Distance> two_body_position(
    const AsteroidData& asteroid, time::EpochTDB t);

}  // namespace astdyn::ephemeris

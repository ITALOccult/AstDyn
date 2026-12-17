/**
 * @file ForceFieldFrames.hpp
 * @brief Working frame, Sun and planet positions used by ForceField.
 */
#ifndef ASTDYN_SRC_PROPAGATION_FORCE_FIELD_FRAMES_HPP
#define ASTDYN_SRC_PROPAGATION_FORCE_FIELD_FRAMES_HPP

#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/propagation/PropagatorSettings.hpp"
#include "astdyn/time/epoch.hpp"

#include <Eigen/Core>
#include <vector>

namespace astdyn::propagation::force_field {

/// GM of a perturber and its position in the working frame [AU].
struct PlanetPosition {
    double gm;
    Eigen::Vector3d pos_au;
};

/// Rotation from J2000 equatorial to the working frame (ecliptic or not).
Eigen::Matrix3d work_rotation(const PropagatorSettings& settings,
                              time::EpochTDB t);

/// Barycentric position of the Sun, J2000 equatorial [AU].
Eigen::Vector3d sun_barycentric_au(
    const ephemeris::PlanetaryEphemeris& ephemeris, time::EpochTDB t);

/// Barycentric positions of the planets switched on by the perturb_* flags
/// (and of the Moon when included), rotated by R_work into the working frame.
std::vector<PlanetPosition> planet_positions(
    const PropagatorSettings& settings,
    ephemeris::EphemerisProvider& provider, time::EpochTDB t,
    const Eigen::Matrix3d& R_work);

}  // namespace astdyn::propagation::force_field

#endif  // ASTDYN_SRC_PROPAGATION_FORCE_FIELD_FRAMES_HPP

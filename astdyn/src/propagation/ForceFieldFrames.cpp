/**
 * @file ForceFieldFrames.cpp
 * @brief Working frame, Sun and planet positions used by ForceField.
 */
#include "ForceFieldFrames.hpp"

#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/propagation/ForceFieldConstants.hpp"

namespace astdyn::propagation::force_field {

namespace {
using ephemeris::CelestialBody;
/// The Moon comes last: it is dropped when include_moon is off.
const CelestialBody PERTURBERS[] = {
    CelestialBody::MERCURY, CelestialBody::VENUS,   CelestialBody::EARTH,
    CelestialBody::MARS,    CelestialBody::JUPITER, CelestialBody::SATURN,
    CelestialBody::URANUS,  CelestialBody::NEPTUNE, CelestialBody::MOON};

/// Switch of each planet in PERTURBERS, same order; the Moon has none.
constexpr bool PropagatorSettings::*const PLANET_SWITCHES[] = {
    &PropagatorSettings::perturb_mercury, &PropagatorSettings::perturb_venus,
    &PropagatorSettings::perturb_earth,   &PropagatorSettings::perturb_mars,
    &PropagatorSettings::perturb_jupiter, &PropagatorSettings::perturb_saturn,
    &PropagatorSettings::perturb_uranus,  &PropagatorSettings::perturb_neptune};

bool is_perturber_enabled(const PropagatorSettings& settings, int index) {
    return index >= PLANET_COUNT || settings.*PLANET_SWITCHES[index];
}

}  // namespace

Eigen::Matrix3d work_rotation(const PropagatorSettings& settings,
                              time::EpochTDB t) {
    return settings.integrate_in_ecliptic
               ? coordinates::ReferenceFrame::j2000_to_ecliptic(t)
               : Eigen::Matrix3d::Identity();
}

Eigen::Vector3d sun_barycentric_au(
    const ephemeris::PlanetaryEphemeris& ephemeris, time::EpochTDB t) {
    return ephemeris.getSunBarycentricPosition(t).to_eigen_si() /
           AU_M;
}

std::vector<PlanetPosition> planet_positions(
    const PropagatorSettings& settings,
    ephemeris::EphemerisProvider& provider, time::EpochTDB t,
    const Eigen::Matrix3d& R_work) {
    const int count =
        settings.include_moon ? PLANET_AND_MOON_COUNT : PLANET_COUNT;
    std::vector<PlanetPosition> planets;
    for (int i = 0; i < count; ++i) {
        if (!is_perturber_enabled(settings, i)) continue;
        planets.push_back(
            {ephemeris::PlanetaryEphemeris::planet_gm(PERTURBERS[i]),
             R_work * Eigen::Vector3d(
                          provider.getPosition(PERTURBERS[i], t).to_eigen_si() /
                          AU_M)});
    }
    return planets;
}

WorkFrame work_frame(const PropagatorSettings& settings,
                     const ephemeris::PlanetaryEphemeris& ephemeris,
                     time::EpochTDB t) {
    const Eigen::Matrix3d rotation = work_rotation(settings, t);
    return {rotation, rotation * sun_barycentric_au(ephemeris, t)};
}

}  // namespace astdyn::propagation::force_field

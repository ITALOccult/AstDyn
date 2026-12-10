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
        const double gm =
            ephemeris::PlanetaryEphemeris::planet_gm(PERTURBERS[i]);
        const Eigen::Vector3d p_ssb =
            R_work *
            Eigen::Vector3d(provider.getPosition(PERTURBERS[i], t)
                                .to_eigen_si() /
                            AU_M);
        planets.push_back({gm, p_ssb});
    }
    return planets;
}

}  // namespace astdyn::propagation::force_field

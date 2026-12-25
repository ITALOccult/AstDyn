#pragma once
/// Fixed choices of the state transition matrix computation.

#include <array>

#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/propagation/PropagatorSettings.hpp"
#include "astdyn/core/MemberPointer.hpp"

namespace astdyn::orbit_determination::stm {

/// The STM has its own RKF78 integrator, so that it does not interfere with
/// the propagator's: initial step [days] and tolerance for the variational
/// equations (1e-13 before).
inline constexpr double STM_INITIAL_STEP_DAYS = 0.1;
inline constexpr double STM_TOLERANCE = 1e-11;

inline constexpr double METERS_PER_AU =
    constants::AU * constants::METERS_PER_KM;
/// Gradient of a point-mass acceleration: -mu/r^3 I + 3 mu/r^5 r r^T.
inline constexpr double GRAVITY_GRADIENT_FACTOR = 3.0;
/// Floors near the celestial poles [m^2] and [m].
inline constexpr double MIN_RHO_XY2_M2 = 1e-12;
inline constexpr double MIN_DEC_DENOMINATOR_M = 1e-6;

/// A planet whose attraction enters the analytical Jacobian.
struct PlanetPartial {
    MemberPointer<propagation::PropagatorSettings, bool> is_enabled;
    ephemeris::CelestialBody body;
    double gm_au3_d2;
};

/// In the order their partials are summed.
inline constexpr std::array<PlanetPartial, 8> PLANET_PARTIALS{{
    {&propagation::PropagatorSettings::perturb_mercury,
     ephemeris::CelestialBody::MERCURY, constants::GM_MERCURY_AU},
    {&propagation::PropagatorSettings::perturb_venus,
     ephemeris::CelestialBody::VENUS, constants::GM_VENUS_AU},
    {&propagation::PropagatorSettings::perturb_earth,
     ephemeris::CelestialBody::EARTH, constants::GM_EARTH_AU},
    {&propagation::PropagatorSettings::perturb_mars,
     ephemeris::CelestialBody::MARS, constants::GM_MARS_AU},
    {&propagation::PropagatorSettings::perturb_jupiter,
     ephemeris::CelestialBody::JUPITER, constants::GM_JUPITER_AU},
    {&propagation::PropagatorSettings::perturb_saturn,
     ephemeris::CelestialBody::SATURN, constants::GM_SATURN_AU},
    {&propagation::PropagatorSettings::perturb_uranus,
     ephemeris::CelestialBody::URANUS, constants::GM_URANUS_AU},
    {&propagation::PropagatorSettings::perturb_neptune,
     ephemeris::CelestialBody::NEPTUNE, constants::GM_NEPTUNE_AU},
}};

}  // namespace astdyn::orbit_determination::stm

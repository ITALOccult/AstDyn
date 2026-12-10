#pragma once
/// Helpers shared by the basic examples: the force model and the AstDyS orbit
/// reader.

#include <astdyn/AstDynEngine.hpp>
#include <astdyn/io/parsers/OrbFitEQ1Parser.hpp>

#include <cstdlib>
#include <stdexcept>
#include <string>

namespace examples {

inline std::string environment_path(const char* name) {
    const char* value = std::getenv(name);
    if (value == nullptr || *value == '\0')
        throw std::runtime_error(std::string(name) + " is not set");
    return value;
}

/// DE440 planets and Moon, the 16 sb441 asteroids, general relativity, J2 of
/// Earth and Sun; RKF78 at tolerance 1e-14. Ephemerides from
/// ASTDYN_EPHEMERIS_PATH and ASTDYN_ASTEROID_SPK.
inline astdyn::AstDynConfig full_force_model() {
    astdyn::AstDynConfig config;
    config.verbose = false;
    config.ephemeris_type = astdyn::EphemerisType::DE441;
    config.ephemeris_file = environment_path("ASTDYN_EPHEMERIS_PATH");
    config.integrator_type = astdyn::IntegratorType::RKF78;
    config.tolerance = 1e-14;
    auto& forces = config.propagator_settings;
    forces.include_planets = forces.include_moon = forces.include_relativity =
        true;
    forces.include_asteroids = forces.use_default_asteroid_set = true;
    forces.include_earth_j2 = forces.include_sun_j2 = true;
    forces.asteroid_ephemeris_file = environment_path("ASTDYN_ASTEROID_SPK");
    return config;
}

/// Keplerian elements of an AstDyS .eq1 file (heliocentric, ecliptic J2000).
inline astdyn::physics::KeplerianStateTyped<astdyn::core::ECLIPJ2000>
read_astdys_orbit(const std::string& path) {
    using astdyn::constants::RAD_TO_DEG;
    const auto elements = astdyn::io::parsers::OrbFitEQ1Parser().parse(path);
    return astdyn::physics::KeplerianStateTyped<astdyn::core::ECLIPJ2000>::
        from_traditional(elements.epoch, elements.semi_major_axis,
                         elements.eccentricity,
                         elements.inclination * RAD_TO_DEG,
                         elements.longitude_asc_node * RAD_TO_DEG,
                         elements.argument_perihelion * RAD_TO_DEG,
                         elements.mean_anomaly * RAD_TO_DEG);
}

}  // namespace examples

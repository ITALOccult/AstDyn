/**
 * @file ForceField.cpp
 * @brief ForceField: asteroid perturbers and the sum of the force terms.
 */
#include "astdyn/propagation/ForceField.hpp"

#include "ForceFieldFrames.hpp"
#include "SharedPerturbers.hpp"
#include "astdyn/propagation/ForceFieldConstants.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace astdyn::propagation {

ForceFieldBodies::ForceFieldBodies(
    const PropagatorSettings& settings,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem)
    : settings_(settings), ephemeris_(std::move(ephem)) {
    if (!settings_.include_asteroids) return;
    asteroids_ = shared_perturbers(settings_);
    report_asteroid_perturbers();
}

// A force model that declares perturbers and then loads none is worse than
// one that declares none: it silently gives less accurate orbits. On (316)
// Goberta, 35 days without perturbers are worth 0.05 arcsec, i.e. 90 km on
// the shadow track.
void ForceFieldBodies::report_asteroid_perturbers() const {
    const size_t n = asteroids_->getAsteroids().size();
    if (n == 0) {
        std::cerr << "[forze] perturbatori asteroidali richiesti ma "
                     "NESSUNO caricato";
        if (settings_.asteroid_ephemeris_file.empty())
            std::cerr << " (nessun file indicato)";
        else
            std::cerr << " (file: " << settings_.asteroid_ephemeris_file
                      << ")";
        std::cerr << std::endl;
    } else if (std::getenv("ASTDYN_FORCE_DEBUG")) {
        std::cerr << "[forze] " << n << " perturbatori asteroidali attivi"
                  << std::endl;
    }
}

Eigen::Vector3d GravityTerms::central_acceleration(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    if (settings_.baricentric_integration && ephemeris_) {
        const Eigen::Vector3d ds =
            force_field::sun_barycentric_au(*ephemeris_, t) - pos_au;
        return (constants::GMS / std::pow(ds.norm(), force_field::CUBE)) * ds;
    }
    const double r_mag = pos_au.norm();
    return -settings_.central_body_gm * pos_au / (r_mag * r_mag * r_mag);
}

Eigen::Vector3d GravityTerms::asteroid_acceleration(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    return asteroids_->computePerturbationRaw(
        pos_au, t.mjd(), force_field::sun_barycentric_au(*ephemeris_, t),
        force_field::perturbation_frame(settings_));
}

Eigen::Vector3d ForceField::total_acceleration(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& vel_au_d) const {
    Eigen::Vector3d acc = central_acceleration(t, pos_au);
    if (settings_.include_planets && ephemeris_) {
        acc += n_body_perturbation(t, pos_au);
    }
    if (settings_.include_asteroids && asteroids_ && ephemeris_) {
        acc += asteroid_acceleration(t, pos_au);
    }
    if (settings_.include_relativity) {
        acc += relativistic_correction(pos_au, vel_au_d);
    }
    acc += j2_correction(t, pos_au);
    add_nongravitational(t, pos_au, vel_au_d, acc);
    return acc;
}

void NonGravitationalTerms::add_nongravitational(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& vel_au_d, Eigen::Vector3d& acc) const {
    if (!settings_.include_yarkovsky && !settings_.include_radiation_pressure)
        return;
    const HeliocentricState helio = heliocentric_state(t, pos_au, vel_au_d);
    if (settings_.include_yarkovsky) acc += yarkovsky_acceleration(helio);
    if (settings_.include_radiation_pressure)
        acc += radiation_pressure_acceleration(helio);
}

}  // namespace astdyn::propagation

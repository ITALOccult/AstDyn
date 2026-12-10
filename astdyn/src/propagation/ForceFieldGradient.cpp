/**
 * @file ForceFieldGradient.cpp
 * @brief ForceField: analytic derivatives (dA/dr = -U_ij, dA/dr2 = -U_ijk).
 *
 * Terms in the gradient: central Kepler, solar J2, DIRECT N-body. Left out
 * ON PURPOSE (physics, not oversight):
 *   - INDIRECT N-body term: depends on the perturber position, not on r;
 *   - relativity / Yarkovsky: ~1e-8 of the Kepler gradient;
 *   - Earth J2.
 * Bodies and frame of the N-body term are exactly those of
 * n_body_perturbation().
 */
#include "astdyn/propagation/ForceField.hpp"

#include "ForceFieldFrames.hpp"
#include "astdyn/propagation/ForceFieldConstants.hpp"
#include "astdyn/propagation/PotentialDerivatives.hpp"

#include <cmath>
#include <vector>

namespace astdyn::propagation {

namespace {

/// Heliocentric positions of the N-body perturbers at t, working frame.
std::vector<force_field::PlanetPosition> nbody_perturbers(
    const PropagatorSettings& st,
    const std::shared_ptr<ephemeris::PlanetaryEphemeris>& eph,
    time::EpochTDB t) {
    std::vector<force_field::PlanetPosition> out;
    if (!st.include_planets || !eph) return out;
    auto provider = eph->getProvider();
    if (!provider) return out;
    const Eigen::Matrix3d R_work = force_field::work_rotation(st, t);
    const Eigen::Vector3d sun_ssb =
        R_work * force_field::sun_barycentric_au(*eph, t);
    for (const auto& planet :
         force_field::planet_positions(st, *provider, t, R_work))
        out.push_back({planet.gm, planet.pos_au - sun_ssb});
    return out;
}

}  // namespace

Eigen::Matrix3d ForceField::acceleration_gradient(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& /*vel_au_d*/) const {
    Eigen::Matrix3d U = kepler_hessian(pos_au, settings_.central_body_gm);
    if (settings_.include_sun_j2)
        U += j2_hessian(pos_au, settings_.central_body_gm, constants::SUN_J2,
                        constants::R_SUN_AU);
    for (const auto& b : nbody_perturbers(settings_, ephemeris_, t))
        U += kepler_hessian(pos_au - b.pos_au, b.gm);
    return -U;
}

math::Tensor3 ForceField::acceleration_second_gradient(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& /*vel_au_d*/) const {
    math::Tensor3 U = kepler_third(pos_au, settings_.central_body_gm);
    if (settings_.include_sun_j2)
        U += j2_third(pos_au, settings_.central_body_gm, constants::SUN_J2,
                      constants::R_SUN_AU);
    for (const auto& b : nbody_perturbers(settings_, ephemeris_, t))
        U += kepler_third(pos_au - b.pos_au, b.gm);
    U *= -1.0;
    return U;
}

// Step metric of AAS: spectral radius ~ largest eigenvalue |2 mu / r^3|,
// summed over all attractors (Kepler + J2 + direct N-body).
double ForceField::gradient_spectral_radius(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    const double rc = pos_au.norm();
    double rho = 2.0 * settings_.central_body_gm / (rc * rc * rc);
    if (settings_.include_sun_j2) {
        const double C = force_field::HALF * settings_.central_body_gm *
                         constants::SUN_J2 * constants::R_SUN_AU *
                         constants::R_SUN_AU;
        rho += force_field::J2_SPECTRAL_FACTOR * std::abs(C) /
               std::pow(rc, force_field::FIFTH_POWER);
    }
    for (const auto& b : nbody_perturbers(settings_, ephemeris_, t)) {
        const double rp = (pos_au - b.pos_au).norm();
        rho += 2.0 * b.gm / (rp * rp * rp);
    }
    return rho;
}

}  // namespace astdyn::propagation

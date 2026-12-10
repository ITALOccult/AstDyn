/**
 * @file ForceFieldPerturbations.cpp
 * @brief ForceField: planets and Moon, relativity, solar and Earth J2.
 */
#include "astdyn/propagation/ForceField.hpp"

#include "ForceFieldFrames.hpp"
#include "astdyn/math/kahan_sum.hpp"
#include "astdyn/propagation/ForceFieldConstants.hpp"

#include <cmath>

namespace astdyn::propagation {

namespace {

/// Zonal J2 of the Earth at rel_eq, Earth-centred J2000 equatorial [AU].
Eigen::Vector3d earth_j2_equatorial(const Eigen::Vector3d& rel_eq) {
    const double r = rel_eq.norm();
    const double re_au = constants::R_EARTH_EQUATORIAL / constants::AU;
    const double factor = -force_field::J2_FACTOR * constants::GM_EARTH_AU *
                          constants::EARTH_J2 * re_au * re_au /
                          std::pow(r, force_field::FIFTH_POWER);
    const double z2_r2 = rel_eq.z() * rel_eq.z() / (r * r);
    return Eigen::Vector3d(
        factor * rel_eq.x() * (1.0 - force_field::J2_Z2_FACTOR * z2_r2),
        factor * rel_eq.y() * (1.0 - force_field::J2_Z2_FACTOR * z2_r2),
        factor * rel_eq.z() *
            (force_field::J2_AXIAL_TERM - force_field::J2_Z2_FACTOR * z2_r2));
}

}  // namespace

Eigen::Vector3d ForceField::n_body_perturbation(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    Eigen::Vector3d acc_p = Eigen::Vector3d::Zero();
    auto provider = ephemeris_->getProvider();
    if (!provider) return acc_p;
    const Eigen::Matrix3d R_work = force_field::work_rotation(settings_, t);
    const Eigen::Vector3d sun_ssb =
        R_work * force_field::sun_barycentric_au(*ephemeris_, t);
    Eigen::Vector3d compensation = Eigen::Vector3d::Zero();
    for (const auto& planet :
         force_field::planet_positions(settings_, *provider, t, R_work)) {
        math::kahan_add(acc_p, compensation,
                        planet_term(planet, pos_au, sun_ssb));
    }
    return acc_p;
}

// Barycentric integration: direct term only. Heliocentric: direct term
// plus the indirect term (the planet's pull on the Sun).
Eigen::Vector3d ForceField::planet_term(
    const force_field::PlanetPosition& planet, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& sun_ssb) const {
    if (settings_.baricentric_integration) {
        const Eigen::Vector3d delta = planet.pos_au - pos_au;
        return planet.gm * delta / std::pow(delta.norm(), force_field::CUBE);
    }
    const Eigen::Vector3d rp = planet.pos_au - sun_ssb;
    const Eigen::Vector3d r1p = pos_au - rp;
    return planet.gm * (-r1p / std::pow(r1p.norm(), force_field::CUBE) -
                        rp / std::pow(rp.norm(), force_field::CUBE));
}

Eigen::Vector3d ForceField::relativistic_correction(
    const Eigen::Vector3d& r, const Eigen::Vector3d& v) const {
    double mu = settings_.central_body_gm;
    double r_mag = r.norm();
    double v2 = v.squaredNorm();
    double r_dot_v = r.dot(v);
    double c2 = constants::SPEED_OF_LIGHT_AU_PER_DAY *
                constants::SPEED_OF_LIGHT_AU_PER_DAY;

    double term1 =
        (2.0 * (settings_.ppn_beta + settings_.ppn_gamma) * mu / r_mag -
         settings_.ppn_gamma * v2);
    double term2 = 2.0 * (1.0 + settings_.ppn_gamma) * r_dot_v;

    return (mu / (c2 * r_mag * r_mag * r_mag)) * (term1 * r + term2 * v);
}

Eigen::Vector3d ForceField::j2_correction(time::EpochTDB t,
                                          const Eigen::Vector3d& pos_au) const {
    Eigen::Vector3d acc_j2 = Eigen::Vector3d::Zero();
    if (settings_.include_sun_j2) acc_j2 = sun_j2_acceleration(pos_au);
    if (settings_.include_earth_j2 && ephemeris_ && ephemeris_->getProvider())
        add_earth_j2(t, pos_au, acc_j2);
    return acc_j2;
}

// Simplified solar J2, about the z axis of the working frame.
Eigen::Vector3d ForceField::sun_j2_acceleration(
    const Eigen::Vector3d& pos_au) const {
    const double r_mag = pos_au.norm();
    const double factor = -force_field::J2_FACTOR *
                          settings_.central_body_gm * constants::SUN_J2 *
                          std::pow(constants::R_SUN_AU / r_mag, 2) /
                          (r_mag * r_mag * r_mag);
    const double z2 = std::pow(pos_au.z() / r_mag, 2);
    return Eigen::Vector3d(
        factor * pos_au.x() * (1.0 - force_field::J2_Z2_FACTOR * z2),
        factor * pos_au.y() * (1.0 - force_field::J2_Z2_FACTOR * z2),
        factor * pos_au.z() *
            (force_field::J2_AXIAL_TERM - force_field::J2_Z2_FACTOR * z2));
}

// Earth J2, zonal term about the Earth's J2000 mean pole (ICRF z; the
// precession of the pole, ~0.36 deg over 26 years, is neglected).
void ForceField::add_earth_j2(time::EpochTDB t, const Eigen::Vector3d& pos_au,
                              Eigen::Vector3d& acc_j2) const {
    const Eigen::Matrix3d R_work = force_field::work_rotation(settings_, t);
    const Eigen::Vector3d rel_eq =
        R_work.transpose() * pos_au - earth_position_au(t);
    if (rel_eq.norm() > force_field::MIN_EARTH_DISTANCE_AU)
        acc_j2 += R_work * earth_j2_equatorial(rel_eq);
}

Eigen::Vector3d ForceField::earth_position_au(time::EpochTDB t) const {
    Eigen::Vector3d earth_eq =
        ephemeris_->getPosition(ephemeris::CelestialBody::EARTH, t)
            .to_eigen_si() /
        force_field::AU_M;
    if (settings_.baricentric_integration) {
        earth_eq += force_field::sun_barycentric_au(*ephemeris_, t);
    }
    return earth_eq;
}

}  // namespace astdyn::propagation

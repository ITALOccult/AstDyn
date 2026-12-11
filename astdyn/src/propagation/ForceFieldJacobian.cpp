/**
 * @file ForceFieldJacobian.cpp
 * @brief ForceField::acceleration_jacobian: dA/dr and dA/dv of every term of
 *        total_acceleration(), with the same switches.
 *
 * Analytic: central body, planets, solar J2, asteroid perturbers,
 * relativity. Central differences: the Earth's J2 and the
 * non-gravitational terms, small and with no closed form worth keeping in
 * step with their models.
 */
#include "astdyn/propagation/ForceField.hpp"

#include "ForceFieldFrames.hpp"
#include "astdyn/propagation/ForceFieldConstants.hpp"
#include "astdyn/propagation/PotentialDerivatives.hpp"

#include <functional>

namespace astdyn::propagation {

namespace {

using force_field::PPN_FACTOR;

/// dA/dr of a = -gm u / |u|^3, where u is the position minus the attractor.
Eigen::Matrix3d point_mass_jacobian(const Eigen::Vector3d& u, double gm) {
    return -kepler_hessian(u, gm);
}

/// Scalars of the relativistic term and their gradients.
struct RelativityTerms {
    double t1;          ///< 2 (beta + gamma) mu / r - gamma v^2
    double t2;          ///< 2 (1 + gamma) r.v
    double k_over_r3;   ///< mu / (c^2 r^3)
    Eigen::Vector3d dt1_dr, dt2_dr, dt1_dv, dt2_dv;
};

RelativityTerms relativity_terms(const PhaseSpacePoint& x,
                                 const PropagatorSettings& s) {
    const Eigen::Vector3d& r = x.pos_au;
    const Eigen::Vector3d& v = x.vel_au_d;
    const double mu = s.central_body_gm;
    const double r_mag = r.norm();
    const double r3 = r_mag * r_mag * r_mag;
    const double c2 = constants::SPEED_OF_LIGHT_AU_PER_DAY *
                      constants::SPEED_OF_LIGHT_AU_PER_DAY;
    const double beta_gamma = PPN_FACTOR * (s.ppn_beta + s.ppn_gamma);
    const double one_gamma = PPN_FACTOR * (1.0 + s.ppn_gamma);
    return {beta_gamma * mu / r_mag - s.ppn_gamma * v.squaredNorm(),
            one_gamma * r.dot(v),
            mu / (c2 * r3),
            -beta_gamma * mu / r3 * r,
            one_gamma * v,
            -PPN_FACTOR * s.ppn_gamma * v,
            one_gamma * r};
}

/// Jacobian of ForceField::relativistic_correction.
AccelerationJacobian relativity_jacobian(const PhaseSpacePoint& x,
                                         const PropagatorSettings& s) {
    const Eigen::Vector3d& r = x.pos_au;
    const Eigen::Vector3d& v = x.vel_au_d;
    const RelativityTerms k = relativity_terms(x, s);
    const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
    const Eigen::Vector3d bracket = k.t1 * r + k.t2 * v;
    const double d_inverse_cube =
        -force_field::INVERSE_CUBE_DERIVATIVE / r.squaredNorm();
    return {k.k_over_r3 * (d_inverse_cube * bracket * r.transpose() +
                           k.t1 * I + r * k.dt1_dr.transpose() +
                           v * k.dt2_dr.transpose()),
            k.k_over_r3 * (r * k.dt1_dv.transpose() + k.t2 * I +
                           v * k.dt2_dv.transpose())};
}

/// Columns of d term / d x by central differences, step relative to |x|.
using TermOfVector = std::function<Eigen::Vector3d(const Eigen::Vector3d&)>;

Eigen::Matrix3d central_differences(const TermOfVector& term,
                                    const Eigen::Vector3d& x) {
    const double step = force_field::JACOBIAN_RELATIVE_STEP * x.norm();
    Eigen::Matrix3d columns;
    for (int j = 0; j < SPACE_DIMENSIONS; ++j) {
        Eigen::Vector3d plus = x;
        Eigen::Vector3d minus = x;
        plus[j] += step;
        minus[j] -= step;
        columns.col(j) = (term(plus) - term(minus)) / (2.0 * step);
    }
    return columns;
}

void add_jacobian(AccelerationJacobian& total,
                  const AccelerationJacobian& term) {
    total.d_position += term.d_position;
    total.d_velocity += term.d_velocity;
}

}  // namespace

AccelerationJacobian ForceField::acceleration_jacobian(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& vel_au_d) const {
    AccelerationJacobian jacobian{gravity_position_jacobian(t, pos_au),
                                  Eigen::Matrix3d::Zero()};
    if (settings_.include_asteroids && asteroids_ && ephemeris_)
        jacobian.d_position += asteroids_->perturbationGradientRaw(
            pos_au, t.mjd(), settings_.integrate_in_ecliptic);
    add_small_terms_jacobian(t, {pos_au, vel_au_d}, jacobian);
    return jacobian;
}

// Same switches as total_acceleration().
void ForceField::add_small_terms_jacobian(
    time::EpochTDB t, const PhaseSpacePoint& point,
    AccelerationJacobian& jacobian) const {
    if (settings_.include_relativity)
        add_jacobian(jacobian, relativity_jacobian(point, settings_));
    if (settings_.include_earth_j2 && ephemeris_ && ephemeris_->getProvider())
        jacobian.d_position += earth_j2_jacobian(t, point.pos_au);
    if (settings_.include_yarkovsky || settings_.include_radiation_pressure)
        add_jacobian(jacobian, nongravitational_jacobian(t, point));
}

// Same branches as central_acceleration(), n_body_perturbation() and
// sun_j2_acceleration().
Eigen::Matrix3d ForceField::gravity_position_jacobian(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    Eigen::Matrix3d d_position;
    if (settings_.baricentric_integration && ephemeris_)
        d_position = point_mass_jacobian(
            pos_au - force_field::sun_barycentric_au(*ephemeris_, t),
            constants::GMS);
    else
        d_position = point_mass_jacobian(pos_au, settings_.central_body_gm);
    if (settings_.include_planets && ephemeris_)
        d_position += planets_position_jacobian(t, pos_au);
    if (settings_.include_sun_j2)
        d_position -= j2_hessian(pos_au, settings_.central_body_gm,
                                 constants::SUN_J2, constants::R_SUN_AU);
    return d_position;
}

// The indirect term of the heliocentric case does not depend on the
// asteroid's position.
Eigen::Matrix3d ForceField::planets_position_jacobian(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    Eigen::Matrix3d d_position = Eigen::Matrix3d::Zero();
    auto provider = ephemeris_->getProvider();
    if (!provider) return d_position;
    const Eigen::Matrix3d R_work = force_field::work_rotation(settings_, t);
    const Eigen::Vector3d sun_ssb =
        R_work * force_field::sun_barycentric_au(*ephemeris_, t);
    const Eigen::Vector3d origin =
        settings_.baricentric_integration ? Eigen::Vector3d::Zero() : sun_ssb;
    for (const auto& planet :
         force_field::planet_positions(settings_, *provider, t, R_work))
        d_position +=
            point_mass_jacobian(pos_au - (planet.pos_au - origin), planet.gm);
    return d_position;
}

Eigen::Matrix3d ForceField::earth_j2_jacobian(
    time::EpochTDB t, const Eigen::Vector3d& pos_au) const {
    return central_differences(
        [&](const Eigen::Vector3d& r) {
            Eigen::Vector3d acc = Eigen::Vector3d::Zero();
            add_earth_j2(t, r, acc);
            return acc;
        },
        pos_au);
}

AccelerationJacobian ForceField::nongravitational_jacobian(
    time::EpochTDB t, const PhaseSpacePoint& point) const {
    auto acceleration = [&](const Eigen::Vector3d& r,
                            const Eigen::Vector3d& v) {
        Eigen::Vector3d acc = Eigen::Vector3d::Zero();
        add_nongravitational(t, r, v, acc);
        return acc;
    };
    return {central_differences(
                [&](const Eigen::Vector3d& r) {
                    return acceleration(r, point.vel_au_d);
                },
                point.pos_au),
            central_differences(
                [&](const Eigen::Vector3d& v) {
                    return acceleration(point.pos_au, v);
                },
                point.vel_au_d)};
}

}  // namespace astdyn::propagation

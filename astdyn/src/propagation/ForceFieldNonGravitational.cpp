/**
 * @file ForceFieldNonGravitational.cpp
 * @brief ForceField: Yarkovsky (Marsden model) and solar radiation pressure.
 */
#include "astdyn/propagation/ForceField.hpp"

#include "ForceFieldFrames.hpp"
#include "astdyn/propagation/ForceFieldConstants.hpp"

#include <cmath>

namespace astdyn::propagation {

ForceField::HeliocentricState NonGravitationalTerms::heliocentric_state(
    time::EpochTDB t, const Eigen::Vector3d& pos_au,
    const Eigen::Vector3d& vel_au_d) const {
    HeliocentricState helio{pos_au, vel_au_d};
    if (!settings_.baricentric_integration || !ephemeris_ ||
        !ephemeris_->getProvider())
        return helio;
    const Eigen::Matrix3d R_work = force_field::work_rotation(settings_, t);
    const Eigen::Vector3d sun_pos_au =
        force_field::sun_barycentric_au(*ephemeris_, t);
    const Eigen::Vector3d sun_vel_au_d =
        ephemeris_->getProvider()
            ->getVelocity(ephemeris::CelestialBody::SUN, t)
            .to_eigen_si() *
        (constants::SECONDS_PER_DAY / force_field::AU_M);
    helio.pos_au -= R_work * sun_pos_au;
    helio.vel_au_d -= R_work * sun_vel_au_d;
    return helio;
}

// g(r) of the JPL non-gravitational model (Marsden et al. 1973; Horizons
// manual): ALN (r/R0)^-NM (1 + (r/R0)^NN)^-NK.
double NonGravitationalTerms::nongrav_g(double dist_au) const {
    const double scaled = dist_au / settings_.nongrav_r0_au;
    return settings_.nongrav_aln * std::pow(scaled, -settings_.nongrav_nm) *
           std::pow(1.0 + std::pow(scaled, settings_.nongrav_nn),
                    -settings_.nongrav_nk);
}

// a = g(r) (A1 r_hat + A2 t_hat + A3 n_hat), r and v heliocentric; t_hat lies
// in the orbital plane, perpendicular to r_hat, on the side of the motion.
Eigen::Vector3d NonGravitationalTerms::yarkovsky_acceleration(
    const HeliocentricState& helio) const {
    const double dist_au = helio.pos_au.norm();
    const Eigen::Vector3d radial_dir = helio.pos_au / dist_au;
    const Eigen::Vector3d normal_dir =
        helio.pos_au.cross(helio.vel_au_d).normalized();
    const Eigen::Vector3d transverse_dir = normal_dir.cross(radial_dir);
    return nongrav_g(dist_au) * (settings_.yarkovsky_a1 * radial_dir +
                                 settings_.yarkovsky_a2 * transverse_dir +
                                 settings_.yarkovsky_a3 * normal_dir);
}

// Radial push away from the Sun: Cr (A/m) P(1 AU) (1 AU / r)^2, converted from
// m/s^2 to AU/day^2.
Eigen::Vector3d NonGravitationalTerms::radiation_pressure_acceleration(
    const HeliocentricState& helio) const {
    const double dist_au = helio.pos_au.norm();
    const double accel_1au_m_s2 = settings_.srp_reflectivity_coefficient *
                                  settings_.srp_area_to_mass_m2_kg *
                                  constants::SOLAR_PRESSURE_1AU_PA;
    return (accel_1au_m_s2 * force_field::MS2_TO_AU_D2 /
            (dist_au * dist_au)) *
           (helio.pos_au / dist_au);
}

}  // namespace astdyn::propagation

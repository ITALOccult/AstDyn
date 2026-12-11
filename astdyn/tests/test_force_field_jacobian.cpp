/**
 * @file test_force_field_jacobian.cpp
 * @brief ForceField::acceleration_jacobian against central differences of
 *        total_acceleration, term by term: each term is switched on alone on
 *        top of the same base, and the difference of the two Jacobians is
 *        compared with the difference of the two finite-difference ones
 *        (the base, Kepler, cancels exactly, so a term 1e-8 of it is still
 *        measured to ~1e-4).
 */
#include <gtest/gtest.h>

#include <cstdlib>
#include <fstream>
#include <functional>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/propagation/ForceField.hpp"

using namespace astdyn;
using namespace astdyn::propagation;

namespace {

const char* env_file(const char* name) {
    const char* path = std::getenv(name);
    return (path && std::ifstream(path).good()) ? path : nullptr;
}

std::shared_ptr<ephemeris::PlanetaryEphemeris> de_ephemeris() {
    AstDynEngine engine;
    AstDynConfig config = engine.config();
    config.verbose = false;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = env_file("ASTDYN_EPHEMERIS_PATH");
    engine.set_config(config);
    return engine.getEphemeris();
}

PropagatorSettings kepler_only() {
    PropagatorSettings s;
    s.include_planets = false;
    s.include_moon = false;
    s.include_asteroids = false;
    s.include_relativity = false;
    s.include_earth_j2 = false;
    s.include_sun_j2 = false;
    return s;
}

const time::EpochTDB kEpoch = time::EpochTDB::from_mjd(61000.0);
const Eigen::Vector3d kPos(2.1, -1.3, 0.4);    // AU, ecliptic
const Eigen::Vector3d kVel(0.006, 0.009, -0.001);  // AU/day

/// [dA/dr | dA/dv] by central differences of total_acceleration.
Eigen::Matrix<double, 3, 6> finite_jacobian(const ForceField& ff,
                                            const Eigen::Vector3d& r,
                                            const Eigen::Vector3d& v) {
    Eigen::Matrix<double, 3, 6> jac;
    const double h_r = 1e-4, h_v = 1e-6;
    for (int j = 0; j < 3; ++j) {
        Eigen::Vector3d rp = r, rm = r, vp = v, vm = v;
        rp[j] += h_r; rm[j] -= h_r; vp[j] += h_v; vm[j] -= h_v;
        jac.col(j) = (ff.total_acceleration(kEpoch, rp, v) -
                      ff.total_acceleration(kEpoch, rm, v)) / (2 * h_r);
        jac.col(3 + j) = (ff.total_acceleration(kEpoch, r, vp) -
                          ff.total_acceleration(kEpoch, r, vm)) / (2 * h_v);
    }
    return jac;
}

Eigen::Matrix<double, 3, 6> analytic_jacobian(const ForceField& ff,
                                              const Eigen::Vector3d& r,
                                              const Eigen::Vector3d& v) {
    const AccelerationJacobian j = ff.acceleration_jacobian(kEpoch, r, v);
    Eigen::Matrix<double, 3, 6> jac;
    jac << j.d_position, j.d_velocity;
    return jac;
}

/// Relative error of the term added by @p with over @p base.
double term_error(const ForceField& base, const ForceField& with,
                  const Eigen::Vector3d& r, const Eigen::Vector3d& v) {
    const Eigen::Matrix<double, 3, 6> fd =
        finite_jacobian(with, r, v) - finite_jacobian(base, r, v);
    const Eigen::Matrix<double, 3, 6> an =
        analytic_jacobian(with, r, v) - analytic_jacobian(base, r, v);
    EXPECT_GT(fd.norm(), 0.0);
    return (an - fd).norm() / fd.norm();
}

}  // namespace

TEST(ForceFieldJacobian, KeplerAndSolarJ2MatchFiniteDifferences) {
    PropagatorSettings s = kepler_only();
    s.include_sun_j2 = true;
    ForceField ff(s);
    const Eigen::Matrix<double, 3, 6> fd = finite_jacobian(ff, kPos, kVel);
    const Eigen::Matrix<double, 3, 6> an = analytic_jacobian(ff, kPos, kVel);
    EXPECT_LT((an - fd).norm() / fd.norm(), 1e-7);
    EXPECT_EQ(an.rightCols<3>().norm(), 0.0);
}

TEST(ForceFieldJacobian, RelativityIncludingVelocityPartials) {
    ForceField base(kepler_only());
    PropagatorSettings s = kepler_only();
    s.include_relativity = true;
    ForceField with(s);
    EXPECT_LT(term_error(base, with, kPos, kVel), 1e-3);
    const AccelerationJacobian j = with.acceleration_jacobian(kEpoch, kPos, kVel);
    EXPECT_GT(j.d_velocity.norm(), 0.0);
}

TEST(ForceFieldJacobian, YarkovskyAndRadiationPressure) {
    ForceField base(kepler_only());
    PropagatorSettings s = kepler_only();
    s.include_yarkovsky = true;
    s.yarkovsky_a1 = 1e-10;
    s.yarkovsky_a2 = -3e-13;
    s.yarkovsky_a3 = 2e-13;
    s.include_radiation_pressure = true;
    s.srp_area_to_mass_m2_kg = 0.01;
    ForceField with(s);
    EXPECT_LT(term_error(base, with, kPos, kVel), 1e-3);
}

TEST(ForceFieldJacobian, PlanetsAndEarthJ2) {
    if (!env_file("ASTDYN_EPHEMERIS_PATH"))
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto eph = de_ephemeris();
    ForceField base(kepler_only(), eph);
    PropagatorSettings s = kepler_only();
    s.include_planets = true;
    s.include_moon = true;
    ForceField planets(s, eph);
    EXPECT_LT(term_error(base, planets, kPos, kVel), 1e-5);
    // Earth J2 matters only near the Earth: 0.01 AU from it.
    const Eigen::Vector3d earth =
        coordinates::ReferenceFrame::j2000_to_ecliptic() *
        eph->getPosition(ephemeris::CelestialBody::EARTH, kEpoch).to_eigen_si() /
        (constants::AU * 1000.0);
    const Eigen::Vector3d near_earth = earth + Eigen::Vector3d(0.01, 0.0, 0.0);
    s.include_earth_j2 = true;
    ForceField earth_j2(s, eph);
    EXPECT_LT(term_error(planets, earth_j2, near_earth, kVel), 1e-3);
}

TEST(ForceFieldJacobian, AsteroidPerturbersNearCeres) {
    const char* spk = env_file("ASTDYN_ASTEROID_SPK");
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !spk)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_ASTEROID_SPK not set";
    const auto eph = de_ephemeris();
    ForceField base(kepler_only(), eph);
    PropagatorSettings s = kepler_only();
    s.include_asteroids = true;
    s.asteroid_ephemeris_file = spk;
    ForceField with(s, eph);
    const auto* perturbers = with.asteroid_perturbations();
    ASSERT_NE(perturbers, nullptr);
    const auto& list = perturbers->getAsteroids();
    const auto ceres = std::find_if(list.begin(), list.end(),
                                    [](const auto& a) { return a.naif_id == 2000001; });
    ASSERT_NE(ceres, list.end());
    const Eigen::Vector3d ceres_au =
        perturbers->getPosition(*ceres, kEpoch).to_eigen_si() /
        (constants::AU * 1000.0);
    const Eigen::Vector3d near_ceres = ceres_au + Eigen::Vector3d(0.03, -0.02, 0.01);
    EXPECT_LT(term_error(base, with, near_ceres, kVel), 1e-3);
}

TEST(ForceFieldJacobian, FullModelMatchesFiniteDifferences) {
    const char* spk = env_file("ASTDYN_ASTEROID_SPK");
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !spk)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_ASTEROID_SPK not set";
    PropagatorSettings s;  // defaults: every gravitational term on
    s.asteroid_ephemeris_file = spk;
    ForceField ff(s, de_ephemeris());
    const Eigen::Matrix<double, 3, 6> fd = finite_jacobian(ff, kPos, kVel);
    const Eigen::Matrix<double, 3, 6> an = analytic_jacobian(ff, kPos, kVel);
    EXPECT_LT((an - fd).norm() / fd.norm(), 1e-7);
}

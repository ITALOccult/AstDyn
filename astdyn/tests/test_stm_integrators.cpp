/**
 * @file test_stm_integrators.cpp
 * @brief State transition matrix of the fit with the propagation's
 *        integrator and the ForceField Jacobian, judged against central
 *        differences of the full propagation (the same forces, the same
 *        integrator: an independent judge of Phi).
 */
#include <gtest/gtest.h>

#include <cstdlib>
#include <fstream>
#include <iostream>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "test_data_path.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/GRKNIntegrator.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"

using namespace astdyn;
using namespace astdyn::propagation;
using namespace astdyn::orbit_determination;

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

/// Every gravitational term on, plus a Yarkovsky A2 (dA/dv != 0).
PropagatorSettings full_forces(const char* asteroid_spk) {
    PropagatorSettings s;
    s.asteroid_ephemeris_file = asteroid_spk;
    s.include_yarkovsky = true;
    s.yarkovsky_a2 = -2e-13;
    return s;
}

constexpr double kTolerance = 1e-13;
constexpr double kT0 = 61000.0;
constexpr double kSpanDays = 400.0;

/// A main-belt orbit (heliocentric ecliptic, AU and AU/day).
Eigen::VectorXd initial_state() {
    Eigen::VectorXd y(6);
    y << 2.31, -1.42, 0.21, 0.0061, 0.0095, -0.0007;
    return y;
}

/// Phi by central differences of Propagator::integrate_raw_au.
Matrix6d finite_difference_phi(Propagator& propagator) {
    Matrix6d phi;
    const Eigen::VectorXd y0 = initial_state();
    for (int j = 0; j < 6; ++j) {
        const double h = (j < 3) ? 1e-4 : 1e-6;
        Eigen::VectorXd yp = y0, ym = y0;
        yp[j] += h;
        ym[j] -= h;
        phi.col(j) = (propagator.integrate_raw_au(yp, kT0, kT0 + kSpanDays) -
                      propagator.integrate_raw_au(ym, kT0, kT0 + kSpanDays)) /
                     (2 * h);
    }
    return phi;
}

Matrix6d stm_phi(std::shared_ptr<Propagator> propagator,
                 const STMSettings& settings) {
    StateTransitionMatrix<core::ECLIPJ2000> stm(propagator,
                                                propagator->get_ephemeris());
    stm.apply_settings(settings);
    if (settings.use_propagator_integrator)
        stm.set_integrator(
            std::make_shared<RKF78Integrator>(0.1, kTolerance));
    const auto x0 = physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(
        time::EpochTDB::from_mjd(kT0), initial_state());
    return stm.compute(x0, time::EpochTDB::from_mjd(kT0 + kSpanDays)).phi;
}

double relative_error(const Matrix6d& a, const Matrix6d& b) {
    return (a - b).norm() / b.norm();
}

/// Fit of the 100 recent AstDyS observations of (203) Pompeja.
io::AstDysFitResult fit_pompeja(const AstDynConfig& config) {
    io::AstDysOrbitFitter fitter;
    fitter.set_config(config);
    fitter.set_observations_file(
        astdyn::testing::test_data_file("pompeja_203_recent100.rwo"));
    fitter.set_elements_file(
        astdyn::testing::test_data_file("pompeja_203.eq1"));
    return fitter.fit();
}

AstDynConfig pompeja_config(IntegratorType type) {
    AstDynConfig config;
    config.verbose = false;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = env_file("ASTDYN_EPHEMERIS_PATH");
    config.integrator_type = type;
    config.tolerance = 1e-12;
    config.propagator_settings.include_asteroids = false;
    return config;
}

bool has_pompeja_inputs() {
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !env_file("ASTDYN_OBSCODES"))
        return false;
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        env_file("ASTDYN_OBSCODES"));
    return !astdyn::testing::test_data_file("pompeja_203.eq1").empty();
}

}  // namespace

TEST(StmIntegrators, PropagatorIntegratorAndForceFieldJacobianMatchPhi) {
    const char* spk = env_file("ASTDYN_ASTEROID_SPK");
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !spk)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_ASTEROID_SPK not set";
    auto propagator = std::make_shared<Propagator>(
        std::make_shared<RKF78Integrator>(0.1, kTolerance), de_ephemeris(),
        full_forces(spk));
    STMSettings coherent;
    coherent.use_force_field_jacobian = true;
    coherent.use_propagator_integrator = true;
    STMSettings numerical = coherent;
    numerical.use_force_field_jacobian = false;
    numerical.use_numerical_jacobian = true;
    STMSettings legacy;
    legacy.use_propagator_integrator = true;
    const Matrix6d phi = stm_phi(propagator, coherent);
    // Central differences of the whole derivative at every step: every
    // term, with no analytic formula in common with the ForceField one.
    const Matrix6d phi_numerical = stm_phi(propagator, numerical);
    const double err_coherent = relative_error(phi, phi_numerical);
    const double err_legacy =
        relative_error(stm_phi(propagator, legacy), phi_numerical);
    const double err_propagation =
        relative_error(phi, finite_difference_phi(*propagator));
    std::cout << "Phi, 400 d. Contro la jacobiana numerica: forze complete "
              << err_coherent << ", gravita' Sole+pianeti " << err_legacy
              << ". Contro le differenze della propagazione: "
              << err_propagation << "\n";
    EXPECT_LT(err_coherent, err_legacy / 10.0);
    EXPECT_LT(err_propagation, 1e-6);
}

TEST(StmIntegrators, RefusesIntegratorsWithoutVariationalEquations) {
    auto propagator = std::make_shared<Propagator>(
        std::make_shared<RKF78Integrator>(0.1, kTolerance), nullptr,
        PropagatorSettings{});
    StateTransitionMatrix<core::ECLIPJ2000> stm(propagator);
    EXPECT_THROW(stm.set_integrator(std::make_shared<AASIntegrator>(
                     1e-2, std::vector<double>{SUN_GM_AU3_DAY2})),
                 std::invalid_argument);
    EXPECT_THROW(stm.set_integrator(std::make_shared<GRKNIntegrator>()),
                 std::invalid_argument);
    EXPECT_NO_THROW(
        stm.set_integrator(std::make_shared<RKF78Integrator>(0.1, 1e-12)));
}

TEST(StmIntegrators, ConfigurationNamesAreChecked) {
    STMSettings s;
    select_stm_jacobian(s, "force_field");
    EXPECT_TRUE(s.use_force_field_jacobian);
    EXPECT_FALSE(s.use_numerical_jacobian);
    select_stm_jacobian(s, "numerical");
    EXPECT_TRUE(s.use_numerical_jacobian);
    EXPECT_FALSE(s.use_force_field_jacobian);
    select_stm_integrator(s, "propagator");
    EXPECT_TRUE(s.use_propagator_integrator);
    EXPECT_THROW(select_stm_jacobian(s, "analitica"), std::invalid_argument);
    EXPECT_THROW(select_stm_integrator(s, "rkf78"), std::invalid_argument);
}

// The partials only steer the iterations: the converged orbit is set by the
// residuals, so the coherent STM must land on the same solution.
TEST(StmIntegrators, FitWithPropagatorIntegratorLandsOnTheSameOrbit) {
    if (!has_pompeja_inputs())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH, ASTDYN_OBSCODES or fixtures";
    const AstDynConfig legacy = pompeja_config(IntegratorType::RKF78);
    AstDynConfig coherent = legacy;
    select_stm_integrator(coherent.stm, "propagator");
    select_stm_jacobian(coherent.stm, "force_field");
    const auto a = fit_pompeja(legacy);
    const auto b = fit_pompeja(coherent);
    ASSERT_TRUE(a.converged);
    ASSERT_TRUE(b.converged);
    std::cout << "Pompeja: da = "
              << (b.fitted_orbit.a.to_au() - a.fitted_orbit.a.to_au())
              << " AU, RMS " << a.rms_ra << "/" << a.rms_dec << " vs "
              << b.rms_ra << "/" << b.rms_dec << ", iterazioni "
              << a.num_iterations << " vs " << b.num_iterations << "\n";
    EXPECT_NEAR(b.fitted_orbit.a.to_au(), a.fitted_orbit.a.to_au(), 1e-8);
    EXPECT_NEAR(b.fitted_orbit.e, a.fitted_orbit.e, 1e-8);
    EXPECT_NEAR(b.rms_ra, a.rms_ra, 1e-3);
    EXPECT_NEAR(b.rms_dec, a.rms_dec, 1e-3);
}

TEST(StmIntegrators, FitRefusesAnIntegratorThatCannotCarryTheStm) {
    if (!has_pompeja_inputs())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH, ASTDYN_OBSCODES or fixtures";
    AstDynConfig config = pompeja_config(IntegratorType::AAS);
    select_stm_integrator(config.stm, "propagator");
    EXPECT_THROW(fit_pompeja(config), std::invalid_argument);
}

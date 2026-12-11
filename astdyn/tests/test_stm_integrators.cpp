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
#include "astdyn/propagation/saba4_integrator.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/propagation/StateTransitionTensor.hpp"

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
                 const STMSettings& settings,
                 std::shared_ptr<Integrator> integrator = nullptr) {
    StateTransitionMatrix<core::ECLIPJ2000> stm(propagator,
                                                propagator->get_ephemeris());
    stm.apply_settings(settings);
    if (!integrator)
        integrator = std::make_shared<RKF78Integrator>(0.1, kTolerance);
    if (settings.use_propagator_integrator) stm.set_integrator(integrator);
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
    select_stm_jacobian(legacy, "gravity");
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
    auto aas = std::make_shared<AASIntegrator>(
        1e-2, std::vector<double>{SUN_GM_AU3_DAY2});
    auto grkn = std::make_shared<GRKNIntegrator>();
    EXPECT_THROW(stm.set_integrator(aas), std::invalid_argument);
    EXPECT_THROW(stm.set_integrator(grkn), std::invalid_argument);
    EXPECT_THROW(stm.set_integrator(std::make_shared<SABA4Integrator>(1.0)),
                 std::invalid_argument);
    aas->enable_variational_equations();
    grkn->enable_variational_equations();
    EXPECT_NO_THROW(stm.set_integrator(aas));
    EXPECT_NO_THROW(stm.set_integrator(grkn));
    EXPECT_NO_THROW(
        stm.set_integrator(std::make_shared<RKF78Integrator>(0.1, 1e-12)));
}

// Since 4.2.0 the defaults follow the propagation (Michele, 2026-12-11).
TEST(StmIntegrators, DefaultsAreCoherentWithThePropagation) {
    const STMSettings s;
    EXPECT_TRUE(s.use_force_field_jacobian);
    EXPECT_FALSE(s.use_numerical_jacobian);
    EXPECT_TRUE(s.use_propagator_integrator);
    EXPECT_TRUE(s.is_dedicated_fallback_allowed);
    EXPECT_TRUE(s.is_transport_with_integrator);
    const auto rk4 = std::make_shared<RK4Integrator>(0.1);
    const auto rkf = std::make_shared<RKF78Integrator>(0.1, kTolerance);
    EXPECT_FALSE(is_integrator_used_for_stm(s, rk4.get()));
    EXPECT_TRUE(is_integrator_used_for_stm(s, rkf.get()));
    STMSettings strict = s;
    select_stm_integrator(strict, "propagator");
    EXPECT_TRUE(is_integrator_used_for_stm(strict, rk4.get()));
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
    select_stm_integrator(s, "auto");
    EXPECT_TRUE(s.use_propagator_integrator);
    EXPECT_TRUE(s.is_dedicated_fallback_allowed);
    select_stm_integrator(s, "dedicated");
    EXPECT_FALSE(s.use_propagator_integrator);
    select_stm_transport(s, "integrator");
    EXPECT_TRUE(s.is_transport_with_integrator);
    select_stm_transport(s, "tensor");
    EXPECT_FALSE(s.is_transport_with_integrator);
    EXPECT_THROW(select_stm_transport(s, "aas"), std::invalid_argument);
}

// The partials only steer the iterations: the converged orbit is set by the
// residuals, so the coherent STM must land on the same solution.
void expect_same_fit(IntegratorType type) {
    AstDynConfig legacy = pompeja_config(type);
    select_stm_integrator(legacy.stm, "dedicated");
    select_stm_jacobian(legacy.stm, "gravity");
    AstDynConfig coherent = pompeja_config(type);
    select_stm_integrator(coherent.stm, "propagator");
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

TEST(StmIntegrators, FitWithPropagatorIntegratorLandsOnTheSameOrbit) {
    if (!has_pompeja_inputs())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH, ASTDYN_OBSCODES or fixtures";
    expect_same_fit(IntegratorType::RKF78);
    expect_same_fit(IntegratorType::AAS);
    expect_same_fit(IntegratorType::GRKN64);
}

TEST(StmIntegrators, FitRefusesAnIntegratorThatCannotCarryTheStm) {
    if (!has_pompeja_inputs())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH, ASTDYN_OBSCODES or fixtures";
    AstDynConfig config = pompeja_config(IntegratorType::SABA4);
    select_stm_integrator(config.stm, "propagator");
    EXPECT_THROW(fit_pompeja(config), std::invalid_argument);
}

// AAS and GRKN64 with the caller's variational equations: the same Phi as
// RKF78 with the same Jacobian, to the accuracy of each method.
TEST(StmIntegrators, AasAndGrknFollowTheForceFieldJacobian) {
    const char* spk = env_file("ASTDYN_ASTEROID_SPK");
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !spk)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_ASTEROID_SPK not set";
    auto propagator = std::make_shared<Propagator>(
        std::make_shared<RKF78Integrator>(0.1, kTolerance), de_ephemeris(),
        full_forces(spk));
    STMSettings coherent;
    coherent.use_force_field_jacobian = true;
    coherent.use_propagator_integrator = true;
    const Matrix6d reference = stm_phi(propagator, coherent);
    auto aas = std::make_shared<AASIntegrator>(
        1e-3, std::vector<double>{SUN_GM_AU3_DAY2});
    aas->enable_variational_equations();
    GRKNSettings grkn_settings;
    grkn_settings.tolerance = 1e-13;
    auto grkn = std::make_shared<GRKNIntegrator>(grkn_settings);
    grkn->enable_variational_equations();
    const double err_aas =
        relative_error(stm_phi(propagator, coherent, aas), reference);
    const double err_grkn =
        relative_error(stm_phi(propagator, coherent, grkn), reference);
    std::cout << "Phi 400 d contro RKF78: AAS " << err_aas << ", GRKN64 "
              << err_grkn << "\n";
    EXPECT_LT(err_aas, 1e-6);
    EXPECT_LT(err_grkn, 1e-6);
}

namespace {

AstDynEngine covariance_engine(const char* spk,
                               IntegratorType type = IntegratorType::RKF78) {
    AstDynEngine engine;
    AstDynConfig config = engine.config();
    config.verbose = false;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = env_file("ASTDYN_EPHEMERIS_PATH");
    config.integrator_type = type;
    config.tolerance = kTolerance;
    config.propagator_settings = full_forces(spk);
    engine.set_config(config);
    return engine;
}

}  // namespace

// The covariance of the normal propagation: Phi from the configured
// integrator and forces must agree with the tensor's own (same forces,
// independent kernel), and so must the nominal state.
TEST(StmIntegrators, EngineTransitionMatrixAgreesWithTheTensor) {
    const char* spk = env_file("ASTDYN_ASTEROID_SPK");
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !spk)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_ASTEROID_SPK not set";
    AstDynEngine engine = covariance_engine(spk);
    const auto x0 = physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(
        time::EpochTDB::from_mjd(kT0), initial_state());
    const auto t1 = time::EpochTDB::from_mjd(kT0 + kSpanDays);
    const auto linear = engine.transition_matrix(x0, t1);
    auto force = std::make_shared<ForceField>(engine.covariance_forces(),
                                              engine.getEphemeris());
    const auto tensor = StateTransitionTensor(force, 1e-5).propagate(x0, t1);
    const double err_phi = relative_error(linear.phi, tensor.phi);
    const double err_pos =
        (linear.final_state.to_eigen_au_aud() -
         tensor.final_state.to_eigen_au_aud()).head<3>().norm();
    std::cout << "Phi 400 d integratore contro tensore: " << err_phi
              << ", posizione " << err_pos << " AU\n";
    EXPECT_LT(err_phi, 1e-5);
    EXPECT_LT(err_pos, 1e-8);
}

// RK4 (the engine's default integrator) cannot carry the STM: with the
// default "auto" the dedicated RKF78 takes over, "propagator" refuses it.
TEST(StmIntegrators, EngineFallsBackToTheDedicatedRkf78) {
    const char* spk = env_file("ASTDYN_ASTEROID_SPK");
    if (!env_file("ASTDYN_EPHEMERIS_PATH") || !spk)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_ASTEROID_SPK not set";
    AstDynEngine engine = covariance_engine(spk, IntegratorType::RK4);
    const auto x0 = physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(
        time::EpochTDB::from_mjd(kT0), initial_state());
    const auto t1 = time::EpochTDB::from_mjd(kT0 + kSpanDays);
    const auto fallback = engine.transition_matrix(x0, t1);
    AstDynEngine reference = covariance_engine(spk);
    const double err =
        relative_error(fallback.phi, reference.transition_matrix(x0, t1).phi);
    std::cout << "Phi con RK4 configurato (RKF78 dedicato): " << err << "\n";
    EXPECT_LT(err, 1e-6);
    AstDynConfig strict = engine.config();
    select_stm_integrator(strict.stm, "propagator");
    engine.set_config(strict);
    EXPECT_THROW(engine.transition_matrix(x0, t1), std::invalid_argument);
}

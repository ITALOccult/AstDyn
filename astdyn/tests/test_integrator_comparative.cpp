/**
 * @file test_integrator_comparative.cpp
 * @brief The integrators of AstDyn compared on real cases.
 *
 * Rewritten on 2026-12-05 on the current API, with the goals of the original
 * test (comparison against JPL Horizons, perihelion passage, convergence of AAS,
 * long two-body propagation), which used a placeholder reference ("Approx dummy") and
 * did not compile any more.
 *
 * References:
 *  - JPL Horizons vectors (heliocentric, ecliptic J2000, AU, AU/d), downloaded
 *    2026-12-05: (9091) Ishidatakaki solution JPL#67, (1566) Icarus solution
 *    JPL#196 (A2 = -3.75258537133e-15 AU/d^2), both with SB441-N16 perturbers;
 *  - the exact two-body solution (Kepler's equation) for the convergence and
 *    ten-year tests, which use no perturbations.
 */

#include <gtest/gtest.h>
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace astdyn;

namespace {
/// AAS around the Sun (GMS, no J2) with the given composition order.
std::shared_ptr<propagation::AASIntegrator> aas_of_order(double precision,
                                                         int order) {
    auto aas = std::make_shared<propagation::AASIntegrator>(
        precision, std::vector<double>{constants::GMS});
    aas->set_order(order);
    return aas;
}
}  // namespace

namespace {

constexpr double AU_KM = constants::AU;
constexpr double AU_M = constants::AU * 1000.0;

const char* ephemeris_path() { return std::getenv("ASTDYN_EPHEMERIS_PATH"); }
const char* asteroid_spk() { return std::getenv("ASTDYN_ASTEROID_SPK"); }
bool is_readable(const char* path) { return path && std::ifstream(path).good(); }

struct HorizonsState { double jd; Eigen::Vector3d pos_au; Eigen::Vector3d vel_au_d; };

physics::KeplerianStateTyped<core::ECLIPJ2000> elements_of(const HorizonsState& s) {
    const Eigen::Vector3d pos_m = s.pos_au * AU_M;
    const Eigen::Vector3d vel_m_s = s.vel_au_d * (AU_M / constants::SECONDS_PER_DAY);
    const auto cart = physics::CartesianStateTyped<core::ECLIPJ2000>::from_si(
        time::EpochTDB::from_jd(s.jd), {pos_m.x(), pos_m.y(), pos_m.z(),
                                        vel_m_s.x(), vel_m_s.y(), vel_m_s.z()});
    return propagation::cartesian_to_keplerian<core::ECLIPJ2000>(cart);
}

struct RunOptions {
    IntegratorType type = IntegratorType::RKF78;
    double tolerance = 1e-12;
    double aas_precision = AstDynConfig{}.aas_precision;
    bool is_full_model = true;
    double a2_au_d2 = 0.0;
};

Eigen::Vector3d propagate_au(const physics::KeplerianStateTyped<core::ECLIPJ2000>& start, double target_jd,
                             const RunOptions& run) {
    AstDynEngine engine;
    AstDynConfig cfg = engine.config();
    cfg.verbose = false;
    cfg.integrator_type = run.type;
    cfg.tolerance = run.tolerance;
    cfg.aas_precision = run.aas_precision;
    auto& s = cfg.propagator_settings;
    s.include_planets = run.is_full_model;
    s.include_moon = run.is_full_model;
    s.include_relativity = run.is_full_model;
    s.include_earth_j2 = run.is_full_model;
    s.include_sun_j2 = run.is_full_model;
    s.include_asteroids = run.is_full_model;
    if (run.is_full_model) {
        cfg.ephemeris_type = EphemerisType::DE441;
        cfg.ephemeris_file = ephemeris_path();
        cfg.asteroid_ephemeris_file = asteroid_spk();
        s.asteroid_ephemeris_file = asteroid_spk();
        s.asteroid_count = 16;
    }
    if (run.a2_au_d2 != 0.0) {
        s.include_yarkovsky = true;
        s.yarkovsky_a2 = run.a2_au_d2;
    }
    engine.set_config(cfg);
    engine.set_initial_orbit(start);
    const auto k = engine.propagate_to(time::EpochTDB::from_jd(target_jd));
    return propagation::keplerian_to_cartesian<core::ECLIPJ2000>(k).position.to_eigen_si() / AU_M;
}

const char* name_of(IntegratorType type) {
    switch (type) {
        case IntegratorType::RKF78: return "RKF78";
        case IntegratorType::GAUSS: return "GAUSS";
        case IntegratorType::RADAU: return "RADAU";
        case IntegratorType::GRKN64: return "GRKN64";
        case IntegratorType::AAS: return "AAS";
        case IntegratorType::SABA4: return "SABA4";
        default: return "?";
    }
}

struct KeplerOrbit { double a_au, e, i_deg, node_deg, peri_deg, m0_deg, epoch_jd; };

physics::KeplerianStateTyped<core::ECLIPJ2000> elements_at(const KeplerOrbit& o, double jd) {
    // Exact two-body motion: only the mean anomaly changes, n = sqrt(GM_sun / a^3).
    const double n_deg_d = std::sqrt(constants::GMS / (o.a_au * o.a_au * o.a_au)) * 180.0 / M_PI;
    const double m_deg = std::fmod(o.m0_deg + n_deg_d * (jd - o.epoch_jd), 360.0);
    return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        time::EpochTDB::from_jd(jd),
        {o.a_au, o.e, o.i_deg, o.node_deg, o.peri_deg, m_deg});
}

Eigen::Vector3d kepler_position_au(const KeplerOrbit& o, double jd) {
    return propagation::keplerian_to_cartesian<core::ECLIPJ2000>(elements_at(o, jd)).position.to_eigen_si() / AU_M;
}

} // namespace

// (9091) Ishidatakaki, one year, full force model: every integrator against Horizons.
TEST(IntegratorComparative, MainBeltOneYearAgainstHorizons) {
    if (!is_readable(ephemeris_path()) || !is_readable(asteroid_spk())) GTEST_SKIP() << "ephemerides not set";
    const HorizonsState start{2461200.5, {1.269470259999056E+00, 2.026793581947066E+00, -8.504783577817436E-02},
                              {-8.104507902611229E-03, 7.768676002210907E-03, -3.290282881190825E-04}};
    const Eigen::Vector3d horizons_au(-1.997050452210808E+00, 2.148067397193729E+00, -9.087558525135642E-02);
    const auto k0 = elements_of(start);
    for (IntegratorType type : {IntegratorType::RKF78, IntegratorType::GAUSS, IntegratorType::RADAU,
                                IntegratorType::GRKN64, IntegratorType::AAS}) {
        RunOptions run;
        run.type = type;
        run.tolerance = 1e-13;
        const auto t0 = std::chrono::steady_clock::now();
        const double error_km = (propagate_au(k0, 2461565.5, run) - horizons_au).norm() * AU_KM;
        const double cpu_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "[9091 +365 d] " << name_of(type) << " " << std::fixed << std::setprecision(3)
                  << error_km << " km, " << std::setprecision(1) << cpu_s << " s\n";
        EXPECT_LT(error_km, 1.0) << name_of(type);
    }
}

// (1566) Icarus through perihelion (q = 0.187 AU on 2026-07-14), with the A2 of JPL#196.
TEST(IntegratorComparative, IcarusThroughPerihelionAgainstHorizons) {
    if (!is_readable(ephemeris_path()) || !is_readable(asteroid_spk())) GTEST_SKIP() << "ephemerides not set";
    const HorizonsState start{2461200.5, {7.670755802854614E-01, -2.730873511117681E-01, -3.263776658387058E-01},
                              {-1.100205046233919E-02, 1.598341538427160E-02, 4.862772617478283E-03}};
    const std::vector<std::pair<double, Eigen::Vector3d>> horizons = {
        {2461235.5, {-8.410519103819149E-02, 1.620844878495679E-01, 3.777416098956849E-02}},
        {2461270.5, {-1.830710550813481E-01, -8.556467876171774E-01, 6.403458093984009E-02}}};
    const auto k0 = elements_of(start);
    for (IntegratorType type : {IntegratorType::RKF78, IntegratorType::GAUSS, IntegratorType::RADAU,
                                IntegratorType::GRKN64, IntegratorType::AAS}) {
        for (const auto& [jd, pos_au] : horizons) {
            RunOptions run;
            run.type = type;
            run.tolerance = 1e-13;
            run.a2_au_d2 = -3.75258537133E-15;
            const auto t0 = std::chrono::steady_clock::now();
            const double error_km = (propagate_au(k0, jd, run) - pos_au).norm() * AU_KM;
            const double cpu_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "[Icarus JD " << std::fixed << std::setprecision(1) << jd << "] " << name_of(type)
                      << " " << std::setprecision(3) << error_km << " km, " << std::setprecision(1) << cpu_s << " s\n";
            EXPECT_LT(error_km, 1.0) << name_of(type) << " JD " << jd;
        }
    }
}

// AAS (order 6, the default) on a two-body orbit, 1000 days, against the exact
// Kepler solution. With compensated summation the error keeps falling as the
// precision is tightened (before 2026-12-05, order 4 without it: 2.1e-4 km at
// 1e-4 and 3.9e-3 km at 1e-6, rounding-limited).
TEST(IntegratorComparative, AASOnKeplerOrbit) {
    const KeplerOrbit orbit{2.7, 0.2, 10.0, 80.0, 70.0, 0.0, 2461200.5};
    const auto k0 = elements_at(orbit, orbit.epoch_jd);
    const double target_jd = 2461200.5 + 1000.0;
    const Eigen::Vector3d exact_au = kepler_position_au(orbit, target_jd);
    double previous_km = 1e300;
    for (double precision : {1e-1, 3e-2, 1e-2, 3e-3}) {
        RunOptions run;
        run.type = IntegratorType::AAS;
        run.aas_precision = precision;
        run.is_full_model = false;
        const double error_km = (propagate_au(k0, target_jd, run) - exact_au).norm() * AU_KM;
        std::cout << "[AAS Kepler 1000 d] precision " << std::scientific << precision << " error "
                  << error_km << " km\n";
        EXPECT_LT(error_km, previous_km) << "precision " << precision;
        previous_km = error_km;
    }
    EXPECT_LT(previous_km, 1e-3);
}

// Ten years of a two-body orbit (no ephemerides) against the exact solution.
TEST(IntegratorComparative, TwoBodyTenYearsAgainstKepler) {
    const KeplerOrbit orbit{2.5, 0.1, 5.0, 0.0, 0.0, 0.0, 2461200.5};
    const auto k0 = elements_at(orbit, orbit.epoch_jd);
    const double target_jd = 2461200.5 + 3652.5;
    const Eigen::Vector3d exact_au = kepler_position_au(orbit, target_jd);
    for (IntegratorType type : {IntegratorType::RKF78, IntegratorType::GAUSS, IntegratorType::RADAU,
                                IntegratorType::GRKN64, IntegratorType::AAS, IntegratorType::SABA4}) {
        RunOptions run;
        run.type = type;
        run.tolerance = 1e-13;
        run.is_full_model = false;
        const double error_km = (propagate_au(k0, target_jd, run) - exact_au).norm() * AU_KM;
        std::cout << "[two-body 10 y] " << name_of(type) << " " << std::scientific << error_km << " km\n";
        // Measured 2026-12-05: RKF78 6.2e-4, Gauss 1.5e-4, GRKN64 7.6e-5, AAS 1.2e-3 km.
        // Radau was 5.1 km (it kept the full step instead of the controlled half
        // steps); with the Richardson-extrapolated solution it is below 1e-3 km.
        EXPECT_LT(error_km, 0.1) << name_of(type);
    }
}

// AAS must not stop early in silence: with precision 1e-6 ten years need more than
// its 20 million steps, and it used to return the state of ~3300 days labelled as
// the requested epoch (110 degrees off in mean anomaly). Now it refuses.
TEST(IntegratorComparative, AASRefusesToStopEarlySilently) {
    // Order 4 at precision 1e-6: ten years need more than the 2e7-step limit.
    propagation::PropagatorSettings s;
    s.include_planets = s.include_moon = s.include_relativity = false;
    s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    propagation::Propagator prop(aas_of_order(1e-6, 4),
                                 std::make_shared<ephemeris::PlanetaryEphemeris>(), s);
    const KeplerOrbit orbit{2.5, 0.1, 5.0, 0.0, 0.0, 0.0, 2461200.5};
    const auto start = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(elements_at(orbit, orbit.epoch_jd));
    EXPECT_ANY_THROW(prop.propagate_cartesian(start, time::EpochTDB::from_jd(orbit.epoch_jd + 3652.5)));
}

// ---------------------------------------------------------------------------
// Empirical order of convergence at fixed step (two-body orbit a = 2.5 AU,
// e = 0.3, 1000 days, exact Kepler solution). Fixed step: huge tolerance and
// minimum step = maximum step. Gauss needs a tight tolerance because there it
// stops the fixed-point iteration of the implicit stages.
// Measured 2026-12-05: RK4 4.0, RKF78 8.2, Gauss 6.0, Radau 5.7 (5 plus the
// Richardson extrapolation), GRKN64 6.0, AAS 4.0 (precision as the step).
// ---------------------------------------------------------------------------
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/GaussIntegrator.hpp>
#include <astdyn/propagation/RadauIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>

namespace {

double fixed_step_error_km(const std::shared_ptr<propagation::Integrator>& integrator) {
    propagation::PropagatorSettings s;
    s.include_planets = s.include_moon = s.include_relativity = false;
    s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    propagation::Propagator prop(integrator, std::make_shared<ephemeris::PlanetaryEphemeris>(), s);
    const KeplerOrbit orbit{2.5, 0.3, 5.0, 30.0, 40.0, 0.0, 2461200.5};
    const auto start = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(elements_at(orbit, orbit.epoch_jd));
    const auto end = prop.propagate_cartesian(start, time::EpochTDB::from_jd(orbit.epoch_jd + 1000.0));
    return (end.position.to_eigen_si() / AU_M - kepler_position_au(orbit, orbit.epoch_jd + 1000.0)).norm() * AU_KM;
}

double observed_order(const std::function<std::shared_ptr<propagation::Integrator>(double)>& make, double h) {
    return std::log2(fixed_step_error_km(make(h)) / fixed_step_error_km(make(h / 2.0)));
}

} // namespace

TEST(IntegratorComparative, OrderOfConvergenceAtFixedStep) {
    using namespace propagation;
    static constexpr double BIG = 1e300;
    struct Case { const char* name; double h; double expected; std::function<std::shared_ptr<Integrator>(double)> make; };
    const std::vector<Case> cases = {
        {"RK4", 2.0, 4.0, [](double h) { return std::make_shared<RK4Integrator>(h); }},
        {"RKF78", 20.0, 8.0, [](double h) { return std::make_shared<RKF78Integrator>(h, BIG, h, h); }},
        {"GAUSS", 10.0, 6.0, [](double h) { return std::make_shared<GaussIntegrator>(GaussSettings{h, 1e-14, 1e-8, h}); }},
        {"RADAU", 20.0, 5.0, [](double h) { return std::make_shared<RadauIntegrator>(RadauSettings{h, BIG, h * 0.999999, h}); }},
        {"GRKN64", 20.0, 6.0, [](double h) { return std::make_shared<GRKNIntegrator>(GRKNSettings{BIG, h, h, h}); }},
        {"AAS4", 0.05, 4.0, [](double h) { return aas_of_order(h, 4); }},
        {"AAS6", 0.2, 6.0, [](double h) { return aas_of_order(h, 6); }},
    };
    for (const auto& c : cases) {
        const double order = observed_order(c.make, c.h);
        std::cout << "[order] " << c.name << " " << std::fixed << std::setprecision(2) << order << "\n";
        EXPECT_GT(order, c.expected - 0.5) << c.name;
    }
}

// SABA4 integrates the Kepler part exactly: on a two-body orbit the error stays
// at rounding level whatever the step (the old free-drift version was second
// order: 3.3e3 km after 1000 days with a 0.5-day step).
TEST(IntegratorComparative, SABA4ExactOnTwoBody) {
    for (double h : {40.0, 10.0, 0.5}) {
        const double err_km = fixed_step_error_km(std::make_shared<propagation::SABA4Integrator>(h, 1e300, h, h));
        std::cout << "[SABA4 two-body] h " << h << " error " << std::scientific << err_km << " km\n";
        EXPECT_LT(err_km, 1e-3);
    }
}

// GRKN64::integrate_at returns the state at each requested epoch, not at the end
// of the step that passed it.
TEST(IntegratorComparative, GRKNIntegrateAtHitsTheEpochs) {
    propagation::PropagatorSettings s;
    s.include_planets = s.include_moon = s.include_relativity = false;
    s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    propagation::Propagator prop(std::make_shared<propagation::GRKNIntegrator>(propagation::GRKNSettings{1e-13, 1.0}), std::make_shared<ephemeris::PlanetaryEphemeris>(), s);
    const KeplerOrbit orbit{2.5, 0.3, 5.0, 30.0, 40.0, 0.0, 2461200.5};
    const auto start = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(elements_at(orbit, orbit.epoch_jd));
    std::vector<time::EpochTDB> epochs;
    for (double d : {0.3, 17.7, 100.1, 365.25}) epochs.push_back(time::EpochTDB::from_jd(orbit.epoch_jd + d));
    const auto states = prop.propagate_ephemeris(start, epochs);
    ASSERT_EQ(states.size(), epochs.size());
    for (size_t i = 0; i < epochs.size(); ++i) {
        const double err_km = (states[i].position.to_eigen_si() / AU_M - kepler_position_au(orbit, epochs[i].jd())).norm() * AU_KM;
        EXPECT_LT(err_km, 1e-3) << "epoch " << i;
    }
}

// GRKN64 counts its force evaluations (six per attempted step) and its step
// sizes; up to 4.2.1 num_function_evals and the step sizes stayed at zero.
TEST(IntegratorComparative, GRKNCountsForceEvaluations) {
    auto integrator = std::make_shared<propagation::GRKNIntegrator>(propagation::GRKNSettings{1e-13, 1.0});
    int calls = 0;
    const propagation::DerivativeFunction two_body = [&calls](double, const Eigen::VectorXd& y) {
        ++calls;
        Eigen::VectorXd dy(6);
        const Eigen::Vector3d r = y.head<3>();
        dy.head<3>() = y.tail<3>();
        dy.tail<3>() = -0.0002959122082855911 * r / std::pow(r.norm(), 3);
        return dy;
    };
    Eigen::VectorXd y0(6);
    y0 << 2.5, 0.0, 0.0, 0.0, 0.0108, 0.001;
    integrator->integrate(two_body, y0, 0.0, 400.0);
    const auto& stats = integrator->statistics();
    EXPECT_GT(stats.num_steps, 0);
    EXPECT_EQ(stats.num_function_evals, calls);
    EXPECT_EQ(stats.num_function_evals, 6 * (stats.num_steps + stats.num_rejected_steps));
    EXPECT_GT(stats.min_step_size, 0.0);
    EXPECT_GE(stats.max_step_size, stats.min_step_size);
}

// Gauss must not return an earlier state silently when it cannot go on.
TEST(IntegratorComparative, GaussRefusesToStopEarlySilently) {
    propagation::PropagatorSettings s;
    s.include_planets = s.include_moon = s.include_relativity = false;
    s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    // min step = max step = 400 days: the implicit stages cannot converge and
    // the step cannot be reduced.
    propagation::Propagator prop(std::make_shared<propagation::GaussIntegrator>(propagation::GaussSettings{400.0, 1e-14, 400.0, 400.0}),
                                 std::make_shared<ephemeris::PlanetaryEphemeris>(), s);
    const KeplerOrbit orbit{2.5, 0.3, 5.0, 30.0, 40.0, 0.0, 2461200.5};
    const auto start = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(elements_at(orbit, orbit.epoch_jd));
    EXPECT_ANY_THROW(prop.propagate_cartesian(start, time::EpochTDB::from_jd(orbit.epoch_jd + 1000.0)));
}

// AAS with velocity-dependent forces: (1566) Icarus, one year, full model with
// relativity, against RKF78 at tolerance 1e-14. The kick used the velocity at
// its start, which made AAS first order in those terms: 2.50 km at precision
// 1e-4, 0.24 km at 1e-5. With the midpoint velocity: 0.0003 km (2026-12-05).
TEST(IntegratorComparative, AASWithRelativityOnIcarus) {
    if (!is_readable(ephemeris_path()) || !is_readable(asteroid_spk())) GTEST_SKIP() << "ephemerides not set";
    const HorizonsState start{2461200.5, {7.670755802854614E-01, -2.730873511117681E-01, -3.263776658387058E-01},
                              {-1.100205046233919E-02, 1.598341538427160E-02, 4.862772617478283E-03}};
    const auto k0 = elements_of(start);
    RunOptions reference;
    reference.type = IntegratorType::RKF78;
    reference.tolerance = 1e-14;
    RunOptions aas;
    aas.type = IntegratorType::AAS;
    const double diff_km = (propagate_au(k0, 2461565.5, aas) - propagate_au(k0, 2461565.5, reference)).norm() * AU_KM;
    std::cout << "[AAS Icarus 1 y] AAS - RKF78 " << std::scientific << diff_km << " km\n";
    EXPECT_LT(diff_km, 0.01);
}

// Default tolerance 1e-14 (2026-12-05): with the engine defaults RKF78 follows
// (9091) to Horizons over three years within 0.1 km (at 1e-12 it was 6.5 km
// after 1000 days and 41 km after 3000).
TEST(IntegratorComparative, DefaultToleranceIsTight) {
    EXPECT_DOUBLE_EQ(AstDynConfig{}.tolerance, 1e-14);
    if (!is_readable(ephemeris_path()) || !is_readable(asteroid_spk())) GTEST_SKIP() << "ephemerides not set";
    const HorizonsState start{2461200.5, {1.269470259999056E+00, 2.026793581947066E+00, -8.504783577817436E-02},
                              {-8.104507902611229E-03, 7.768676002210907E-03, -3.290282881190825E-04}};
    // Horizons, (9091) at JD 2462200.5 (+1000 days), downloaded 2026-12-05.
    const Eigen::Vector3d horizons_au(2.666987540911546E-01, -2.026165858135059E+00, 8.557369634156585E-02);
    RunOptions run;
    run.tolerance = AstDynConfig{}.tolerance;
    const double error_km = (propagate_au(elements_of(start), 2462200.5, run) - horizons_au).norm() * AU_KM;
    std::cout << "[default tolerance] (9091) +1000 d " << std::fixed << std::setprecision(3) << error_km << " km\n";
    EXPECT_LT(error_km, 0.5);
}

// Symplectic behaviour of AAS on a two-body orbit (e = 0.6, 200 orbits, precision
// 0.08, large steps so that truncation dominates). With the step chosen from the
// start state the energy drifts linearly (measured -7.2e-9 every 50 orbits); with
// the time-symmetric step it stays bounded (~6e-11). Angular momentum is conserved
// to rounding by both (central force).
namespace {
double aas_energy_error(bool is_time_symmetric, double orbits) {
    propagation::PropagatorSettings s;
    s.include_planets = s.include_moon = s.include_relativity = false;
    s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    auto aas = std::make_shared<propagation::AASIntegrator>(0.08);
    aas->set_time_symmetric_step(astdyn::core::Switch{is_time_symmetric});
    propagation::Propagator prop(aas, std::make_shared<ephemeris::PlanetaryEphemeris>(), s);
    const double a = 2.5;
    const double period = 2.0 * M_PI * std::sqrt(a * a * a / constants::GMS);
    const auto k0 =
        physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            time::EpochTDB::from_jd(2461200.5), {a, 0.6, 5.0, 30.0, 40.0, 0.0});
    const auto c0 = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(k0);
    auto energy = [](const physics::CartesianStateTyped<core::ECLIPJ2000>& c) {
        const Eigen::Vector3d r = c.position.to_eigen_si() / AU_M;
        const Eigen::Vector3d v = c.velocity.to_eigen_si() * (constants::SECONDS_PER_DAY / AU_M);
        return 0.5 * v.squaredNorm() - constants::GMS / r.norm();
    };
    const auto end = prop.propagate_cartesian(c0, time::EpochTDB::from_jd(2461200.5 + orbits * period));
    return (energy(end) - energy(c0)) / std::abs(energy(c0));
}
} // namespace

TEST(IntegratorComparative, AASTimeSymmetricStepHasNoEnergyDrift) {
    const double adaptive_50 = aas_energy_error(false, 50), adaptive_200 = aas_energy_error(false, 200);
    const double symmetric_50 = aas_energy_error(true, 50), symmetric_200 = aas_energy_error(true, 200);
    std::cout << "[AAS energy] adaptive " << std::scientific << adaptive_50 << " " << adaptive_200
              << " | time-symmetric " << symmetric_50 << " " << symmetric_200 << "\n";
    EXPECT_GT(std::abs(adaptive_200), 3.0 * std::abs(adaptive_50));      // linear drift
    EXPECT_LT(std::abs(symmetric_200), 1e-9);                            // bounded
    EXPECT_LT(std::abs(symmetric_200), 0.05 * std::abs(adaptive_200));
}

// integrate_at() retried the initial step size forever: after a rejection
// the next attempt was again the initial step, rejected again, until the
// limit of 5,000,000 attempts (an orbit at 0.3 AU with a 0.5 day first step).
// It must adapt like integrate() and agree with it.
TEST(RadauIntegrateAt, AdaptsAfterRejectedStep) {
    const double mu = 2.9591220828559115e-4;
    const propagation::DerivativeFunction kepler = [mu](double, const Eigen::VectorXd& y) {
        Eigen::VectorXd dy(6);
        const Eigen::Vector3d r = y.head<3>();
        const double rn = r.norm();
        dy.head<3>() = y.segment<3>(3);
        dy.tail<3>() = -mu * r / (rn * rn * rn);
        return dy;
    };
    Eigen::VectorXd y0(6);
    y0 << 0.3, 0.0, 0.0, 0.0, 0.055, 0.004;
    propagation::RadauIntegrator at(propagation::RadauSettings{0.5});
    propagation::RadauIntegrator full(propagation::RadauSettings{0.5});
    const auto states = at.integrate_at(kepler, y0, 0.0, {5.0, 20.0, 60.0});
    ASSERT_EQ(states.size(), 3u);
    const Eigen::VectorXd y60 = full.integrate(kepler, y0, 0.0, 60.0);
    EXPECT_LT((states[2] - y60).head<3>().norm(), 1e-9);
    EXPECT_GT(at.statistics().num_rejected_steps, 0);
}

// integrate_at() read t_targets.back() of an empty list (undefined
// behaviour, a crash in practice). No targets: no states.
TEST(GRKNIntegrateAt, NoTargetsGivesNoStates) {
    propagation::GRKNIntegrator grkn;
    Eigen::VectorXd y0(6);
    y0 << 2.2, -0.5, 0.1, 0.003, 0.0105, -0.0008;
    const propagation::DerivativeFunction zero =
        [](double, const Eigen::VectorXd& y) {
            return Eigen::VectorXd::Zero(y.size()).eval();
        };
    EXPECT_TRUE(grkn.integrate_at(zero, y0, 0.0, {}).empty());
}

// integrate_steps() recorded only the initial state: the steps were taken
// but none was stored. Every accepted step must be there, ending at tf with
// the state integrate() gives.
TEST(GRKNIntegrateSteps, RecordsEveryStep) {
    const double mu = 2.9591220828559115e-4;
    const propagation::DerivativeFunction kepler =
        [mu](double, const Eigen::VectorXd& y) {
            Eigen::VectorXd dy(6);
            const Eigen::Vector3d r = y.head<3>();
            const double rn = r.norm();
            dy.head<3>() = y.segment<3>(3);
            dy.tail<3>() = -mu * r / (rn * rn * rn);
            return dy;
        };
    Eigen::VectorXd y0(6);
    y0 << 2.2, -0.5, 0.1, 0.003, 0.0105, -0.0008;
    propagation::GRKNIntegrator stepper;
    propagation::StepHistory history;
    stepper.integrate_steps(kepler, y0, {0.0, 30.0}, history);
    ASSERT_EQ(history.t.size(), history.y.size());
    EXPECT_EQ(history.t.size(),
              static_cast<size_t>(stepper.statistics().num_steps) + 1);
    EXPECT_DOUBLE_EQ(history.t.back(), 30.0);
    propagation::GRKNIntegrator direct;
    EXPECT_EQ(history.y.back(), direct.integrate(kepler, y0, 0.0, 30.0));
}

namespace {

/// Two-body field with the state transition matrix stored row by row after
/// the state, as StateTransitionMatrix packs it.
Eigen::VectorXd kepler_with_stm(double, const Eigen::VectorXd& y) {
    const double mu = 2.9591220828559115e-4;
    const Eigen::Vector3d r = y.head<3>();
    const double rn = r.norm();
    Eigen::VectorXd dy(y.size());
    dy.head<3>() = y.segment<3>(3);
    dy.segment<3>(3) = -mu * r / (rn * rn * rn);
    if (y.size() == 6) return dy;
    Eigen::Matrix<double, 6, 6> a = Eigen::Matrix<double, 6, 6>::Zero();
    a.block<3, 3>(0, 3).setIdentity();
    a.block<3, 3>(3, 0) = -mu * (Eigen::Matrix3d::Identity() / (rn * rn * rn) -
                                 3.0 * r * r.transpose() / std::pow(rn, 5));
    using RowMajor66 = Eigen::Matrix<double, 6, 6, Eigen::RowMajor>;
    Eigen::Map<RowMajor66>(dy.data() + 6) =
        a * Eigen::Map<const RowMajor66>(y.data() + 6);
    return dy;
}

Eigen::Matrix<double, 6, 6> stm_of(const Eigen::VectorXd& y) {
    using RowMajor66 = Eigen::Matrix<double, 6, 6, Eigen::RowMajor>;
    return Eigen::Map<const RowMajor66>(y.data() + 6);
}

}  // namespace

// AAS and GRKN propagate the matrix themselves; they wrote it column by
// column while StateTransitionMatrix reads it row by row, so with either
// integrator the partials of the differential corrections were transposed.
// Starting from a non-symmetric matrix M, the result must be Phi(t) M in the
// row-by-row layout, as RKF78 gives it.
TEST(IntegratorStm, AasAndGrknUseTheRowMajorLayout) {
    Eigen::VectorXd y0(42);
    y0.head<6>() << 2.2, -0.5, 0.1, 0.003, 0.0105, -0.0008;
    Eigen::Matrix<double, 6, 6> m = Eigen::Matrix<double, 6, 6>::Identity();
    m(0, 3) = 2.0;
    m(4, 1) = -0.5;
    using RowMajor66 = Eigen::Matrix<double, 6, 6, Eigen::RowMajor>;
    Eigen::Map<RowMajor66>(y0.data() + 6) = m;
    propagation::RKF78Integrator rkf78(0.5, 1e-13);
    const auto reference = stm_of(rkf78.integrate(kepler_with_stm, y0, 0, 200));
    propagation::AASIntegrator aas(1e-3);
    propagation::GRKNIntegrator grkn;
    const double scale = reference.norm();
    EXPECT_LT((stm_of(aas.integrate(kepler_with_stm, y0, 0, 200)) - reference)
                      .norm() / scale, 1e-9);
    EXPECT_LT((stm_of(grkn.integrate(kepler_with_stm, y0, 0, 200)) - reference)
                      .norm() / scale, 1e-9);
}

// Targets before t0 in time order (as the residuals of a fit pass them) and
// on both sides: GRKN ran one trip through them in the given order and came
// back wrong by up to 2.3 AU at -300 days.
TEST(IntegratorTargets, GrknAcceptsTargetsInAnyOrderLikeRkf78) {
    Eigen::VectorXd y0(6);
    y0 << 2.2, -0.5, 0.1, 0.003, 0.0105, -0.0008;
    const std::vector<double> targets = {-300, -200, -100, 50, -250, 0, 120};
    propagation::RKF78Integrator rkf78(0.1, 1e-13);
    propagation::GRKNSettings settings;
    settings.tolerance = 1e-12;
    propagation::GRKNIntegrator grkn(settings);
    const auto reference = rkf78.integrate_at(kepler_with_stm, y0, 0, targets);
    const auto states = grkn.integrate_at(kepler_with_stm, y0, 0, targets);
    ASSERT_EQ(states.size(), targets.size());
    for (size_t i = 0; i < targets.size(); ++i)
        EXPECT_LT((states[i] - reference[i]).head<3>().norm(), 1e-9)
            << "t = " << targets[i];
}

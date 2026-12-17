/**
 * @file bench_manual.cpp
 * @brief Measurements quoted in the Scientific Reference Manual.
 *
 * Every number of the chapters on integrators, propagation, the state
 * transition matrix and performance comes from one run of this program,
 * whose output is kept next to it (results/). Usage:
 *
 *   bench_manual <de440s.bsp> <sb441-n16.bsp> <203_astdys_latest.eq1>
 *
 * The orbit is (203) Pompeja (AstDyS-2, epoch MJD 61000 TDT). Times are
 * wall-clock milliseconds of the propagation call only, min and max of
 * REPEAT runs after one warm-up run; a single thread unless stated.
 */
#include <astdyn/AstDyn.hpp>
#include <astdyn/io/parsers/OrbFitEQ1Parser.hpp>
#include <astdyn/orbit_determination/StateTransitionMatrix.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/GaussIntegrator.hpp>
#include <astdyn/propagation/RadauIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>

#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace astdyn;
using Ecl = core::ECLIPJ2000;
using Elements = physics::KeplerianStateTyped<Ecl>;
using State = physics::CartesianStateTyped<Ecl>;
using propagation::Integrator;
using propagation::PropagatorSettings;

namespace {

constexpr int REPEAT = 5;
constexpr double EPOCH_MJD = 61000.0;
constexpr double INITIAL_STEP_DAYS = 0.1;
constexpr double KM_PER_AU = 149597870.7;
constexpr double GM_SUN_AU3_D2 = 2.9591220828559115e-4;

struct Files {
    std::string planets;
    std::string asteroids;
    std::string eq1;
};

struct Timing {
    double min_ms;
    double max_ms;
};

Timing time_it(const std::function<void()>& work) {
    work();  // warm-up: ephemeris files, caches
    Timing t{1e300, 0.0};
    for (int k = 0; k < REPEAT; ++k) {
        const auto start = std::chrono::steady_clock::now();
        work();
        const std::chrono::duration<double, std::milli> elapsed =
            std::chrono::steady_clock::now() - start;
        t.min_ms = std::min(t.min_ms, elapsed.count());
        t.max_ms = std::max(t.max_ms, elapsed.count());
    }
    return t;
}

Elements pompeja(const std::string& eq1) {
    const auto e = io::parsers::OrbFitEQ1Parser().parse(eq1);
    return Elements::from_traditional(
        e.epoch, {e.semi_major_axis, e.eccentricity,
                  e.inclination * constants::RAD_TO_DEG,
                  e.longitude_asc_node * constants::RAD_TO_DEG,
                  e.argument_perihelion * constants::RAD_TO_DEG,
                  e.mean_anomaly * constants::RAD_TO_DEG});
}

std::shared_ptr<ephemeris::PlanetaryEphemeris> planets(const Files& f) {
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    ephem->setProvider(std::make_shared<ephemeris::DE441Provider>(f.planets));
    return ephem;
}

// The default force model of the application (as the repeatable
// validation): DE440 planets and Moon, the 16 sb441 asteroids from their
// SPK, general relativity, J2 of the Earth and of the Sun.
PropagatorSettings full_model(const Files& f) {
    PropagatorSettings s;
    s.asteroid_ephemeris_file = f.asteroids;
    s.exclude_asteroids_list = {203};
    return s;
}

PropagatorSettings sun_only() {
    PropagatorSettings s;
    s.include_planets = s.include_moon = s.include_asteroids = false;
    s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = false;
    return s;
}

Eigen::Vector3d position_km(const State& s) {
    return s.to_eigen_au_aud().head<3>() * KM_PER_AU;
}

struct Run {
    State final_state;
    propagation::IntegrationStatistics stats;
    Timing timing;
};

Run propagate(const Files& f, std::shared_ptr<Integrator> integrator,
              const PropagatorSettings& settings, double days,
              bool is_timed = true) {
    propagation::Propagator prop(integrator, planets(f), settings);
    const State initial = propagation::keplerian_to_cartesian(pompeja(f.eq1));
    const auto target = time::EpochTDB::from_mjd(EPOCH_MJD + days);
    Run run{prop.propagate_cartesian(initial, target), prop.statistics(),
            {0.0, 0.0}};
    if (is_timed)
        run.timing = time_it([&] { prop.propagate_cartesian(initial, target); });
    return run;
}

std::shared_ptr<Integrator> rkf78(double tolerance) {
    return std::make_shared<propagation::RKF78Integrator>(INITIAL_STEP_DAYS,
                                                          tolerance);
}

// 1. Propagation time against tolerance and arc.
void propagation_timing(const Files& f) {
    std::printf("\n[1] Propagation, RKF78, full model\n");
    std::printf("tolerance arc_days steps f_evals min_ms max_ms\n");
    for (double tol : {1e-10, 1e-12, 1e-13, 1e-14})
        for (double days : {60.0, 365.25, 3652.5}) {
            const Run r = propagate(f, rkf78(tol), full_model(f), days);
            std::printf("%.0e %.2f %d %d %.3f %.3f\n", tol, days,
                        r.stats.num_steps, r.stats.num_function_evals,
                        r.timing.min_ms, r.timing.max_ms);
        }
}

// 2. Contribution of each term of the force model: the full model minus
// one term, distance of the final positions.
void force_model_terms(const Files& f) {
    std::printf("\n[2] Force model terms, RKF78 1e-14, full minus one term\n");
    std::printf("variant arc_days delta_km min_ms\n");
    struct Variant {
        const char* name;
        std::function<void(PropagatorSettings&)> change;
    };
    const std::vector<Variant> variants = {
        {"full", [](PropagatorSettings&) {}},
        {"no_relativity", [](auto& s) { s.include_relativity = false; }},
        {"no_asteroids", [](auto& s) { s.include_asteroids = false; }},
        {"no_moon", [](auto& s) { s.include_moon = false; }},
        {"no_earth_j2", [](auto& s) { s.include_earth_j2 = false; }},
        {"no_sun_j2", [](auto& s) { s.include_sun_j2 = false; }},
        {"no_planets", [](auto& s) { s.include_planets = false; }},
        {"sun_only", [](auto& s) { s = sun_only(); }},
    };
    for (double days : {365.25, 3652.5}) {
        const Run ref = propagate(f, rkf78(1e-14), full_model(f), days, false);
        for (const auto& v : variants) {
            PropagatorSettings s = full_model(f);
            v.change(s);
            const Run r = propagate(f, rkf78(1e-14), s, days);
            const double d = (position_km(r.final_state) -
                              position_km(ref.final_state)).norm();
            std::printf("%s %.2f %.6g %.3f\n", v.name, days, d,
                        r.timing.min_ms);
        }
    }
}

struct NamedIntegrator {
    const char* name;
    std::function<std::shared_ptr<Integrator>()> make;
};

std::vector<NamedIntegrator> integrators() {
    using namespace propagation;
    return {
        {"RKF78_1e-12", [] { return rkf78(1e-12); }},
        {"RKF78_1e-14", [] { return rkf78(1e-14); }},
        {"RKF78_1e-15", [] { return rkf78(1e-15); }},
        {"RK4_0.5d", [] { return std::make_shared<RK4Integrator>(0.5); }},
        {"Gauss", [] {
             return std::make_shared<GaussIntegrator>(
                 GaussSettings{INITIAL_STEP_DAYS});
         }},
        {"Radau", [] {
             return std::make_shared<RadauIntegrator>(
                 RadauSettings{INITIAL_STEP_DAYS});
         }},
        {"GRKN", [] { return std::make_shared<GRKNIntegrator>(); }},
        {"AAS", [] { return std::make_shared<AASIntegrator>(); }},
        {"SABA4", [] { return std::make_shared<SABA4Integrator>(); }},
    };
}

// 3. Integrators with their default settings on the full model, 10 years,
// against RKF78 at tolerance 1e-14.
void integrator_comparison(const Files& f) {
    std::printf("\n[3] Integrators, full model, defaults, vs RKF78 1e-14\n");
    std::printf("integrator arc_days delta_km steps f_evals min_ms\n");
    for (double days : {365.25, 3652.5}) {
        const Run ref = propagate(f, rkf78(1e-14), full_model(f), days, false);
        for (const auto& n : integrators()) {
            const Run r = propagate(f, n.make(), full_model(f), days);
            const double d = (position_km(r.final_state) -
                              position_km(ref.final_state)).norm();
            std::printf("%s %.2f %.4g %d %d %.3f\n", n.name, days, d,
                        r.stats.num_steps, r.stats.num_function_evals,
                        r.timing.min_ms);
        }
    }
}

double energy_au2_d2(const State& s) {
    const Eigen::VectorXd y = s.to_eigen_au_aud();
    return 0.5 * y.tail<3>().squaredNorm() - GM_SUN_AU3_D2 / y.head<3>().norm();
}

// 4. Two-body problem (Sun only), 100 years: relative energy error.
void energy_conservation(const Files& f) {
    std::printf("\n[4] Two-body energy, Sun only, 100 years\n");
    std::printf("integrator rel_energy_error steps min_ms\n");
    const double days = 36525.0;
    const State initial = propagation::keplerian_to_cartesian(pompeja(f.eq1));
    const double e0 = energy_au2_d2(initial);
    for (const auto& n : integrators()) {
        const Run r = propagate(f, n.make(), sun_only(), days);
        std::printf("%s %.3g %d %.3f\n", n.name,
                    std::abs(energy_au2_d2(r.final_state) / e0 - 1.0),
                    r.stats.num_steps, r.timing.min_ms);
    }
}

// 5. Cost of the state transition matrix against the state alone.
void stm_cost(const Files& f) {
    std::printf("\n[5] State transition matrix, RKF78 1e-12, full model\n");
    std::printf("arc_days state_ms stm_ms ratio det_phi\n");
    auto ephem = planets(f);
    auto prop = std::make_shared<propagation::Propagator>(rkf78(1e-12), ephem,
                                                          full_model(f));
    orbit_determination::StateTransitionMatrix<Ecl> stm(prop, ephem);
    const State initial = propagation::keplerian_to_cartesian(pompeja(f.eq1));
    for (double days : {60.0, 365.25}) {
        const auto target = time::EpochTDB::from_mjd(EPOCH_MJD + days);
        const Timing ts =
            time_it([&] { prop->propagate_cartesian(initial, target); });
        double det = 0.0;
        const Timing tm = time_it(
            [&] { det = stm.compute(initial, target).phi.determinant(); });
        std::printf("%.2f %.3f %.3f %.2f %.12f\n", days, ts.min_ms, tm.min_ms,
                    tm.min_ms / ts.min_ms, det);
    }
}

// 6. Batch of independent propagations with OpenMP, one propagator per
// orbit; the orbits differ in the mean anomaly.
void batch(const Files& f) {
    std::printf("\n[6] Batch: 64 orbits x 365.25 d, RKF78 1e-12, full model\n");
    std::printf("threads min_ms speedup\n");
    const int n = 64;
    const Elements base = pompeja(f.eq1);
    double t1 = 0.0;
    for (int threads : {1, 2, 4}) {
        omp_set_num_threads(threads);
        const Timing t = time_it([&] {
#pragma omp parallel for schedule(dynamic)
            for (int k = 0; k < n; ++k) {
                Elements e = base;
                e.M = astrometry::Angle::from_deg(5.625 * k);
                propagation::Propagator prop(rkf78(1e-12), planets(f),
                                             full_model(f));
                prop.propagate_cartesian(
                    propagation::keplerian_to_cartesian(e),
                    time::EpochTDB::from_mjd(EPOCH_MJD + 365.25));
            }
        });
        if (threads == 1) t1 = t.min_ms;
        std::printf("%d %.1f %.2f\n", threads, t.min_ms, t1 / t.min_ms);
    }
    omp_set_num_threads(1);
}

}  // namespace

int main(int argc, char* argv[]) {
    if (argc < 4) {
        std::fprintf(stderr,
                     "usage: %s de440s.bsp sb441-n16.bsp 203.eq1\n", argv[0]);
        return 1;
    }
    const Files f{argv[1], argv[2], argv[3]};
    omp_set_num_threads(1);
    std::printf("AstDyn %s, orbit (203) Pompeja, epoch MJD %.1f\n",
                Version::string, EPOCH_MJD);
    propagation_timing(f);
    force_model_terms(f);
    integrator_comparison(f);
    energy_conservation(f);
    stm_cost(f);
    batch(f);
    return 0;
}

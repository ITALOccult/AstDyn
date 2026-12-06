// Confronto AAS, RKF78, GRKN64, SABA4 contro Horizons ((9091), (1566) Icarus) e contro la
// soluzione esatta a due corpi, a +30, 100, 365, 1000, 3000 giorni da JD 2461200.5, con il
// tempo di calcolo di ogni propagazione (una propagazione per data, dall'epoca iniziale).
// Parametri come i default dell'app: passo iniziale 0.1 d, tolleranza 1e-12, AAS 1e-4.
// Uso: integ_compare <cartella con i file Horizons h_<obj>_<jd>.txt>
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>
#include <astdyn/propagation/RadauIntegrator.hpp>
#include <astdyn/propagation/GaussIntegrator.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
using namespace astdyn;
using namespace astdyn::propagation;

constexpr double AU_M = constants::AU * 1000.0;
constexpr double EPOCH = 2461200.5;
int last_evals = 0;
const double DAYS[] = {30, 100, 365, 1000, 3000};

struct Vec6 { Eigen::Vector3d r, v; };

Vec6 read_horizons(const std::string& dir, const std::string& obj, double jd) {
    char name[256]; std::snprintf(name, sizeof name, "%s/h_%s_%.1f.txt", dir.c_str(), obj.c_str(), jd);
    std::ifstream in(name); std::string line; bool in_data = false;
    while (std::getline(in, line)) {
        if (line.rfind("$$SOE", 0) == 0) { in_data = true; continue; }
        if (in_data) {
            std::stringstream ss(line); std::string f; std::vector<std::string> v;
            while (std::getline(ss, f, ',')) v.push_back(f);
            return {{std::stod(v[2]), std::stod(v[3]), std::stod(v[4])}, {std::stod(v[5]), std::stod(v[6]), std::stod(v[7])}};
        }
    }
    std::fprintf(stderr, "manca %s\n", name); std::exit(1);
}

physics::CartesianStateTyped<core::ECLIPJ2000> state_of(const Vec6& s, double jd) {
    const Eigen::Vector3d p = s.r * AU_M, v = s.v * (AU_M / constants::SECONDS_PER_DAY);
    return physics::CartesianStateTyped<core::ECLIPJ2000>::from_si(time::EpochTDB::from_jd(jd), p.x(), p.y(), p.z(), v.x(), v.y(), v.z());
}

std::shared_ptr<Integrator> make(const std::string& name) {
    if (name == "RKF78") return std::make_shared<RKF78Integrator>(0.1, std::getenv("RKF_TOL") ? std::atof(std::getenv("RKF_TOL")) : 1e-12, 1e-6, std::getenv("RKF_HMAX") ? std::atof(std::getenv("RKF_HMAX")) : 100.0);
    if (name == "GRKN64") return std::make_shared<GRKNIntegrator>(1e-12, 0.1);
    if (name == "AAS") { auto a = std::make_shared<AASIntegrator>(std::getenv("AAS_PREC") ? std::atof(std::getenv("AAS_PREC")) : 1e-2, std::vector<double>{constants::GMS}); a->set_time_symmetric_step(std::getenv("AAS_SYM") != nullptr); return a; }
    if (name == "RADAU") return std::make_shared<RadauIntegrator>(0.1, 1e-12);
    if (name == "GAUSS") return std::make_shared<GaussIntegrator>(0.1, 1e-12);
    if (name == "RK4") return std::make_shared<RK4Integrator>(0.1);
    return std::make_shared<SABA4Integrator>(0.1, 1e-12);
}

void run_case(const char* label, const physics::CartesianStateTyped<core::ECLIPJ2000>& start,
              const std::vector<Eigen::Vector3d>& reference_au, std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem,
              const PropagatorSettings& settings) {
    std::vector<std::string> names = {"RKF78", "AAS", "GRKN64", "SABA4", "RADAU", "GAUSS", "RK4"};
    if (const char* only = std::getenv("INTEGS")) {
        names.clear(); std::stringstream ss(only); std::string x;
        while (std::getline(ss, x, ',')) names.push_back(x);
    }
    for (const std::string& integ_name : names) {
        const char* integ = integ_name.c_str();
        for (size_t k = 0; k < 5; ++k) {
            const auto t0 = std::chrono::steady_clock::now();
            std::string result;
            try {
                Propagator prop(make(integ), ephem, settings);
                const auto end = prop.propagate_cartesian(start, time::EpochTDB::from_jd(EPOCH + DAYS[k]));
                const Eigen::Vector3d r = end.position.to_eigen_si() / AU_M;
                last_evals = prop.statistics().num_function_evals;
                char buf[64]; std::snprintf(buf, sizeof buf, "%.4g km", (r - reference_au[k]).norm() * constants::AU);
                result = buf;
            } catch (const std::exception& e) { result = std::string("ERRORE: ") + e.what(); }
            const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::printf("%s | %s | +%4.0f d | %s | %.2f s | valutazioni %d\n", label, integ, DAYS[k], result.c_str(), s, last_evals);
            std::fflush(stdout);
        }
    }
}

int main(int argc, char** argv) {
    const std::string dir = argv[1];
    AstDynEngine engine;
    AstDynConfig cfg = engine.config();
    cfg.verbose = false;
    cfg.ephemeris_type = EphemerisType::DE441;
    cfg.ephemeris_file = std::getenv("ASTDYN_EPHEMERIS_PATH");
    cfg.asteroid_ephemeris_file = std::getenv("ASTDYN_ASTEROID_SPK");
    auto& s = cfg.propagator_settings;
    s.include_planets = s.include_moon = s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = true;
    s.asteroid_count = 16;
    s.asteroid_ephemeris_file = cfg.asteroid_ephemeris_file;
    engine.set_config(cfg);
    auto ephem = engine.getEphemeris();
    const PropagatorSettings full = engine.config().propagator_settings;

    for (const std::string obj : {"9091", "1566"}) {
        std::vector<Eigen::Vector3d> ref;
        for (double d : DAYS) ref.push_back(read_horizons(dir, obj, EPOCH + d).r);
        PropagatorSettings settings = full;
        if (obj == "1566") { settings.include_yarkovsky = true; settings.yarkovsky_a2 = -3.75258537133E-15; } // JPL#196
        run_case(obj == "9091" ? "(9091) vs Horizons" : "(1566) Icarus vs Horizons",
                 state_of(read_horizons(dir, obj, EPOCH), EPOCH), ref, ephem, settings);
    }
    // Due corpi esatto: a = 2.5 AU, e = 0.1, i = 5 deg, M0 = 0 (stessa orbita del test).
    PropagatorSettings two_body = full;
    two_body.include_planets = two_body.include_moon = two_body.include_relativity = false;
    two_body.include_earth_j2 = two_body.include_sun_j2 = two_body.include_asteroids = false;
    const double a = 2.5, n_deg = std::sqrt(constants::GMS / (a * a * a)) * 180.0 / M_PI;
    auto kep = [&](double jd) {
        return keplerian_to_cartesian<core::ECLIPJ2000>(physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            time::EpochTDB::from_jd(jd), a, 0.1, 5.0, 0.0, 0.0, std::fmod(n_deg * (jd - EPOCH), 360.0)));
    };
    std::vector<Eigen::Vector3d> exact;
    for (double d : DAYS) exact.push_back(kep(EPOCH + d).position.to_eigen_si() / AU_M);
    run_case("due corpi esatto", kep(EPOCH), exact, ephem, two_body);
}

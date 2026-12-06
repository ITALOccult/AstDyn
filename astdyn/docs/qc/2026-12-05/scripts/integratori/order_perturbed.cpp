// Ordine a passo fisso con il modello di forze completo: (9091), 1000 giorni da JD 2461200.5
// (stato Horizons), riferimento RKF78 con tolleranza 1e-14 e stesso modello.
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/GaussIntegrator.hpp>
#include <astdyn/propagation/RadauIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
using namespace astdyn; using namespace astdyn::propagation;
constexpr double BIG = 1e300;
std::shared_ptr<Integrator> fixed(const std::string& n, double h) {
    if (n == "RK4") return std::make_shared<RK4Integrator>(h);
    if (n == "RKF78") return std::make_shared<RKF78Integrator>(h, BIG, h, h);
    if (n == "GAUSS") return std::make_shared<GaussIntegrator>(h, 1e-14, 1e-8, h);
    if (n == "RADAU") return std::make_shared<RadauIntegrator>(h, BIG, h * 0.999999, h);
    if (n == "GRKN64") return std::make_shared<GRKNIntegrator>(BIG, h, h, h);
    if (n == "SABA4") return std::make_shared<SABA4Integrator>(h, BIG, h, h);
    return std::make_shared<AASIntegrator>(h, std::vector<double>{constants::GMS});
}
int main(int argc, char** argv) {
    AstDynEngine engine; AstDynConfig cfg = engine.config(); cfg.verbose = false;
    cfg.ephemeris_type = EphemerisType::DE441; cfg.ephemeris_file = std::getenv("ASTDYN_EPHEMERIS_PATH");
    cfg.asteroid_ephemeris_file = std::getenv("ASTDYN_ASTEROID_SPK");
    auto& s = cfg.propagator_settings;
    s.include_planets = s.include_moon = s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = true;
    s.asteroid_count = 16; s.asteroid_ephemeris_file = cfg.asteroid_ephemeris_file;
    engine.set_config(cfg);
    const PropagatorSettings settings = engine.config().propagator_settings;
    const double AU_M = constants::AU * 1000.0, jd0 = 2461200.5;
    const Eigen::Vector3d r0(1.269470259999056E+00, 2.026793581947066E+00, -8.504783577817436E-02), v0(-8.104507902611229E-03, 7.768676002210907E-03, -3.290282881190825E-04);
    const Eigen::Vector3d p = r0 * AU_M, v = v0 * (AU_M / constants::SECONDS_PER_DAY);
    const auto start = physics::CartesianStateTyped<core::ECLIPJ2000>::from_si(time::EpochTDB::from_jd(jd0), p.x(), p.y(), p.z(), v.x(), v.y(), v.z());
    const auto target = time::EpochTDB::from_jd(jd0 + 1000.0);
    Propagator ref_prop(std::make_shared<RKF78Integrator>(0.1, 1e-14), engine.getEphemeris(), settings);
    const Eigen::Vector3d ref = ref_prop.propagate_cartesian(start, target).position.to_eigen_si();
    const std::string name = argv[1]; double prev = 0;
    for (int i = 2; i < argc; ++i) {
        const double h = std::atof(argv[i]);
        Propagator prop(fixed(name, h), engine.getEphemeris(), settings);
        const double err = (prop.propagate_cartesian(start, target).position.to_eigen_si() - ref).norm() / 1000.0;
        std::printf("%s h=%g errore=%.4e km", name.c_str(), h, err);
        if (prev > 0) std::printf("  ordine=%.2f", std::log(prev / err) / std::log(std::atof(argv[i-1]) / h));
        std::printf("\n"); prev = err;
    }
}

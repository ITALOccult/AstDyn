// Ordine di convergenza empirico a passo fisso su un'orbita a due corpi
// (a = 2.5 AU, e = 0.3, 1000 giorni) contro la soluzione esatta di Keplero.
// Passo fisso: tolleranza enorme e passo minimo = massimo = h.
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/GaussIntegrator.hpp>
#include <astdyn/propagation/RadauIntegrator.hpp>
#include <astdyn/propagation/OrbFitIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
using namespace astdyn; using namespace astdyn::propagation;
constexpr double BIG = 1e300;
std::shared_ptr<Integrator> fixed(const std::string& n, double h) {
    if (n == "RK4") return std::make_shared<RK4Integrator>(h);
    if (n == "RKF78") return std::make_shared<RKF78Integrator>(h, BIG, h, h);
    if (n == "GAUSS") return std::make_shared<GaussIntegrator>(h, 1e-14, 1e-8, h);  // la tolleranza qui governa Picard
    if (n == "RADAU") return std::make_shared<RadauIntegrator>(h, BIG, h * 0.999999, h);
    if (n == "GRKN64") return std::make_shared<GRKNIntegrator>(BIG, h, h, h);
    if (n == "SABA4") return std::make_shared<SABA4Integrator>(h, BIG, h, h);
    if (n == "ORBFIT_RK4") return std::make_shared<OrbFitRK4Integrator>(h);
    if (n == "ORBFIT_DP") return std::make_shared<OrbFitDPIntegrator>(h, BIG, h, h);
    return std::make_shared<AASIntegrator>(h, std::vector<double>{constants::GMS}); // h = precisione
}
int main(int argc, char** argv) {
    const std::string name = argv[1];
    PropagatorSettings s; s.include_planets = s.include_moon = s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    const double epoch = 2461200.5, a = 2.5, e = 0.3, days = 1000.0;
    const double n_deg = std::sqrt(constants::GMS / (a*a*a)) * 180.0 / M_PI;
    auto kep = [&](double jd) { return keplerian_to_cartesian<core::ECLIPJ2000>(physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        time::EpochTDB::from_jd(jd), a, e, 5.0, 30.0, 40.0, std::fmod(n_deg * (jd - epoch), 360.0))); };
    double prev = 0;
    for (int i = 2; i < argc; ++i) {
        const double h = std::atof(argv[i]);
        auto integ = fixed(name, h);
        Propagator prop(integ, ephem, s);
        const auto t0 = std::chrono::steady_clock::now();
        try {
            auto end = prop.propagate_cartesian(kep(epoch), time::EpochTDB::from_jd(epoch + days));
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            const double err = (end.position.to_eigen_si() - kep(epoch + days).position.to_eigen_si()).norm() / 1000.0;
            std::printf("%s h=%g errore=%.4e km passi=%d valutazioni=%d tfin=%.3f tempo=%.3f s", name.c_str(), h, err, integ->statistics().num_steps, integ->statistics().num_function_evals, integ->statistics().final_time, sec);
            if (prev > 0) std::printf("  ordine osservato=%.2f", std::log(prev / err) / std::log(std::atof(argv[i-1]) / h));
            std::printf("\n"); prev = err;
        } catch (const std::exception& ex) { std::printf("%s h=%g ERRORE %s\n", name.c_str(), h, ex.what()); prev = 0; }
    }
}

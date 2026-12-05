// Sonda: un integratore su un'orbita a due corpi (soluzione esatta di Keplero).
// Uso: integ_probe <RK4|RKF78|GAUSS|RADAU|GRKN64|AAS|SABA4> <param> <giorni> <e> [passo_iniziale]
//   param = tolleranza (o precisione per AAS, passo fisso per RK4)
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/GaussIntegrator.hpp>
#include <astdyn/propagation/RadauIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
using namespace astdyn; using namespace astdyn::propagation;
int main(int argc, char** argv) {
    const std::string name = argv[1]; const double p = std::atof(argv[2]), days = std::atof(argv[3]), e = std::atof(argv[4]);
    const double h0 = argc > 5 ? std::atof(argv[5]) : 0.1;
    std::shared_ptr<Integrator> integ;
    if (name == "RK4") integ = std::make_shared<RK4Integrator>(p);
    else if (name == "RKF78") integ = std::make_shared<RKF78Integrator>(h0, p);
    else if (name == "GAUSS") integ = std::make_shared<GaussIntegrator>(h0, p);
    else if (name == "RADAU") integ = std::make_shared<RadauIntegrator>(h0, p);
    else if (name == "GRKN64") integ = std::make_shared<GRKNIntegrator>(p, h0);
    else if (name == "AAS") integ = std::make_shared<AASIntegrator>(p, std::vector<double>{constants::GMS});
    else integ = std::make_shared<SABA4Integrator>(h0, p);
    PropagatorSettings s; s.include_planets = s.include_moon = s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    auto ephem = std::make_shared<ephemeris::PlanetaryEphemeris>();
    const double AU_M = constants::AU * 1000.0, epoch = 2461200.5, a = 2.5;
    const double n_deg = std::sqrt(constants::GMS / (a*a*a)) * 180.0 / M_PI;
    auto kep = [&](double jd) { return keplerian_to_cartesian<core::ECLIPJ2000>(physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        time::EpochTDB::from_jd(jd), a, e, 5.0, 30.0, 40.0, std::fmod(n_deg * (jd - epoch), 360.0))); };
    Propagator prop(integ, ephem, s);
    const auto t0 = std::chrono::steady_clock::now();
    try {
        auto end = prop.propagate_cartesian(kep(epoch), time::EpochTDB::from_jd(epoch + days));
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const double err = (end.position.to_eigen_si() - kep(epoch + days).position.to_eigen_si()).norm() / 1000.0;
        std::printf("%s p=%g giorni=%g e=%g errore=%.4e km tempo=%.3f s passi=%zu valutazioni=%zu\n", name.c_str(), p, days, e, err, sec,
                    (size_t)integ->statistics().num_steps, (size_t)integ->statistics().num_function_evals);
    } catch (const std::exception& ex) { std::printf("%s p=%g giorni=%g ERRORE %s\n", name.c_str(), p, days, ex.what()); }
}

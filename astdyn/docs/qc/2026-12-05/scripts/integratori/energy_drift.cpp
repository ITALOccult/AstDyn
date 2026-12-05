// Errore relativo di energia e di momento angolare nel tempo, su un'orbita a due corpi.
// Uso: energy_drift <integratore> <e> <orbite> <campioni>  (campioni a multipli del periodo)
//   integratori: AAS_ADAPT (default, precisione 1e-2), AAS_FIXED_<h> (passo fisso h giorni),
//                RKF78_<tol>, GRKN_<tol>, SABA4_FIXED_<h>
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/core/Constants.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/AASIntegrator.hpp>
#include <astdyn/propagation/GRKNIntegrator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <cstdlib>
using namespace astdyn; using namespace astdyn::propagation;
std::shared_ptr<Integrator> make(const std::string& n) {
    auto num = [&](const std::string& p) { return std::stod(n.substr(n.rfind('_') + 1)); };
    if (n == "AAS_ADAPT") return std::make_shared<AASIntegrator>();
    if (n.rfind("AAS6_ADAPT", 0) == 0) return std::make_shared<AASIntegrator>(num(n));
    if (n.rfind("AAS6SYM", 0) == 0) { auto a = std::make_shared<AASIntegrator>(num(n)); a->set_time_symmetric_step(true); return a; }
    if (n.rfind("AAS4_ADAPT", 0) == 0) return std::make_shared<AASIntegrator>(num(n), std::vector<double>{constants::GMS}, 0.0, 0.004650467261, 4);
    if (n.rfind("AAS_FIXED", 0) == 0) { auto a = std::make_shared<AASIntegrator>(); a->set_fixed_step(num(n)); return a; }
    if (n.rfind("RKF78", 0) == 0) return std::make_shared<RKF78Integrator>(0.1, num(n));
    if (n.rfind("GRKN", 0) == 0) return std::make_shared<GRKNIntegrator>(num(n), 0.1);
    const double h = num(n); return std::make_shared<SABA4Integrator>(h, 1e300, h, h);
}
int main(int argc, char** argv) {
    const std::string name = argv[1]; const double e = std::atof(argv[2]), orbits = std::atof(argv[3]); const int samples = std::atoi(argv[4]);
    PropagatorSettings s; s.include_planets = s.include_moon = s.include_relativity = s.include_earth_j2 = s.include_sun_j2 = s.include_asteroids = false;
    s.include_relativity = std::getenv("REL") != nullptr;  // relativita' del Sole (dipende dalla velocita')
    const double AU_M = constants::AU * 1000.0, jd0 = 2461200.5, a = 2.5;
    const double period = 2.0 * M_PI * std::sqrt(a * a * a / constants::GMS);
    const double days = orbits * period;
    auto k0 = physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(time::EpochTDB::from_jd(jd0), a, e, 5.0, 30.0, 40.0, 0.0);
    auto c0 = keplerian_to_cartesian<core::ECLIPJ2000>(k0);
    auto energy = [&](const physics::CartesianStateTyped<core::ECLIPJ2000>& c, double& h) {
        Eigen::Vector3d r = c.position.to_eigen_si() / AU_M, v = c.velocity.to_eigen_si() * (constants::SECONDS_PER_DAY / AU_M);
        h = r.cross(v).norm(); return 0.5 * v.squaredNorm() - constants::GMS / r.norm(); };
    double h0; const double E0 = energy(c0, h0);
    std::vector<time::EpochTDB> epochs;
    for (int i = 1; i <= samples; ++i) epochs.push_back(time::EpochTDB::from_jd(jd0 + days * i / samples));
    // Una propagazione separata per ogni campione, dall'epoca iniziale: niente
    // interpolazione fra i passi (integrate_at di RKF78 interpola).
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<physics::CartesianStateTyped<core::ECLIPJ2000>> states;
    for (const auto& ep : epochs) {
        Propagator prop(make(name), std::make_shared<ephemeris::PlanetaryEphemeris>(), s);
        states.push_back(prop.propagate_cartesian(c0, ep));
    }
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s e=%g giorni=%g tempo=%.2f s\n", name.c_str(), e, days, sec);
    for (int i = 0; i < samples; ++i) { double h; const double E = energy(states[i], h);
        std::printf("  t=%8.0f d  dE/E=%+.3e  dh/h=%+.3e\n", days * (i + 1) / samples, (E - E0) / std::abs(E0), (h - h0) / h0); }
}

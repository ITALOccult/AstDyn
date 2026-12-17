// O-C of the loaded .rwo for the AstDyS orbit (or, with a 4th argument,
// for the fitted orbit; DEFAULTFIT=1 uses the default profile). Output:
// station MJD dRA dDec outlier. NOAST=1 drops the asteroid perturbers.
#include <cstdlib>
#include "example_setup.hpp"
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <cstdio>
using namespace astdyn;
int main(int argc, char** argv) {
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(argv[3]);
    AstDynConfig config = examples::full_force_model();
    config.fit_use_rwo_selection = std::getenv("DEFAULTFIT") == nullptr;
    if (std::getenv("NOAST")) config.propagator_settings.include_asteroids = false;
    if (std::getenv("NOREL")) config.propagator_settings.include_relativity = false;
    // ASTCOUNT=N: the N most massive DE441 perturbers instead of sb441-n16.
    if (const char* n = std::getenv("ASTCOUNT")) {
        config.propagator_settings.asteroid_count = std::atoi(n);
        config.propagator_settings.use_default_asteroid_set = false;
    }
    if (const char* l = std::getenv("ASTLIST")) {
        config.propagator_settings.include_asteroids_list.clear();
        for (const char* p = l; *p;) { config.propagator_settings.include_asteroids_list.push_back(std::atoi(p)); while (*p && *p != ',') ++p; if (*p) ++p; }
        config.propagator_settings.use_default_asteroid_set = false;
    }
    AstDynEngine engine(config);
    engine.set_initial_orbit(examples::read_astdys_orbit(argv[1]));
    engine.load_observations(argv[2]);
    if (argc > 4) { auto f = engine.fit_orbit(); std::fprintf(stderr, "fit %d obs rms %.3f\n", f.num_observations, f.rms_total_arcsec); engine.set_initial_orbit(f.orbit); }
    for (const auto& r : engine.orbit_residuals())
        std::printf("%s %.6f %.4f %.4f %d\n", r.observatory_code.c_str(), r.time.mjd(), r.residual_ra.to_arcsec(), r.residual_dec.to_arcsec(), (int)r.outlier);
}

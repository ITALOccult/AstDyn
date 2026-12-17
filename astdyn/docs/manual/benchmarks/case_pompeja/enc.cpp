// Minimum distance (203) Pompeja - (511) Davida, 1870-2026, AstDyS orbit.
#include "example_setup.hpp"
#include <astdyn/ephemeris/AsteroidPerturbations.hpp>
#include <astdyn/coordinates/ReferenceFrame.hpp>
#include <cstdio>
#include <cstdlib>
using namespace astdyn;
int main(int argc, char** argv) {
    AstDynConfig config = examples::full_force_model();
    AstDynEngine engine(config);
    engine.set_initial_orbit(examples::read_astdys_orbit(argv[1]));
    ephemeris::AsteroidPerturbations ap;
    ap.loadSelection(0, {std::atoi(argv[2])});
    ap.loadSPK(std::getenv("ASTDYN_ASTEROID_SPK"));
    const auto& body = ap.getAsteroids().back();
    auto states = engine.compute_ephemeris(time::EpochTDB::from_mjd(atof(argv[3])), time::EpochTDB::from_mjd(atof(argv[4])), 0.5);
    double best = 1e9, tbest = 0;
    for (const auto& s : states) {
        auto pe = coordinates::ReferenceFrame::transform_pos<core::GCRF, core::ECLIPJ2000>(s.position, s.epoch);
        auto q = ap.getPosition(body, s.epoch);
        double d = (pe.to_eigen_si() - q.to_eigen_si()).norm() / 1.495978707e11;
        if (d < best) { best = d; tbest = s.epoch.mjd(); }
    }
    std::printf("%s min %.5f AU at MJD %.1f\n", body.name.c_str(), best, tbest);
}

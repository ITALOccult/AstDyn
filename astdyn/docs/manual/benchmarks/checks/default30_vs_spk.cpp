// Distance between the positions of the legacy 30-asteroid table (two-body
// from its elements) and sb441-n16.bsp at the table epoch (J2000), chapter 7.
#include <astdyn/ephemeris/AsteroidPerturbations.hpp>
#include <cstdio>
#include <cstdlib>
using namespace astdyn;
int main() {
    ephemeris::AsteroidPerturbations el, spk;
    el.loadDefault30Asteroids(); spk.loadDefault30Asteroids(); spk.loadSPK(std::getenv("ASTDYN_ASTEROID_SPK"));
    const auto t = time::EpochTDB::from_mjd(51544.5);
    for (size_t i = 0; i < el.getAsteroids().size(); ++i) {
        const auto& a = el.getAsteroids()[i];
        auto p1 = el.getPosition(a, t).to_eigen_si(); auto p2 = spk.getPosition(spk.getAsteroids()[i], t).to_eigen_si();
        double d = (p1 - p2).norm() / 1.495978707e11;
        if (d > 1e-9) std::printf("%s %.3f AU\n", a.name.c_str(), d);
    }
}

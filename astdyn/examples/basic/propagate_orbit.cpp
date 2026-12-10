/**
 * @file propagate_orbit.cpp
 * @brief Reads an AstDyS orbit (.eq1) and propagates it to another date with
 * the full force model.
 *
 *   propagate_orbit <orbit.eq1> <target MJD TDB>
 *
 * Needs ASTDYN_EPHEMERIS_PATH (DE440, e.g. de440s.bsp) and ASTDYN_ASTEROID_SPK
 * (sb441-n16.bsp), both installed by tools/ioccultcalc_setup.py. Example with
 * the validation data:
 *
 *   propagate_orbit astdyn/validation/data/astdys/9091.eq1 61399.0
 */
#include "example_setup.hpp"

#include <cstdio>
#include <exception>

using namespace astdyn;

namespace {

void print_elements(
    const char* label,
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& orbit) {
    std::printf(
        "%-10s MJD %.4f TDB: a = %.9f AU  e = %.9f  i = %.6f deg  M = %.6f "
        "deg\n",
        label, orbit.epoch.mjd(), orbit.a.to_au(), orbit.e, orbit.i.to_deg(),
        orbit.M.to_deg());
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::fprintf(stderr,
                     "usage: propagate_orbit <orbit.eq1> <target MJD TDB>\n");
        return 1;
    }
    try {
        AstDynEngine engine(examples::full_force_model());
        engine.set_initial_orbit(examples::read_astdys_orbit(argv[1]));
        print_elements("initial", engine.orbit());
        print_elements(
            "propagated",
            engine.propagate_to(time::EpochTDB::from_mjd(std::stod(argv[2]))));
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "propagate_orbit: %s\n", error.what());
        return 1;
    }
}

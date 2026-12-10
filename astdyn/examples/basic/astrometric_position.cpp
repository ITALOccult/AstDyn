/**
 * @file astrometric_position.cpp
 * @brief Geocentric astrometric right ascension and declination of an asteroid
 * at a date, the quantity JPL Horizons gives with QUANTITIES=1.
 *
 *   astrometric_position <orbit.eq1> <MJD TT>
 *
 * Needs ASTDYN_EPHEMERIS_PATH and ASTDYN_ASTEROID_SPK (see
 * propagate_orbit.cpp). Example:
 *
 *   astrometric_position astdyn/validation/data/astdys/9091.eq1 61200.0
 *
 * The validation (validation/README.md, test C) compares exactly this with
 * Horizons.
 */
#include "example_setup.hpp"

#include <astdyn/time/TimeScale.hpp>

#include <cmath>
#include <cstdio>
#include <exception>

using namespace astdyn;

namespace {

void print_sexagesimal(const char* label, double value,
                       double units_per_degree) {
    const double total = std::abs(value) * units_per_degree;
    const int whole = static_cast<int>(total);
    const int minutes = static_cast<int>((total - whole) * 60.0);
    const double seconds = ((total - whole) * 60.0 - minutes) * 60.0;
    std::printf("%s %c%02d %02d %09.6f\n", label, value < 0 ? '-' : '+', whole,
                minutes, seconds);
}

// Astrometric place: annual aberration and light deflection are not applied.
ApparentPlace astrometric_place(AstDynEngine& engine, double mjd_tt) {
    AstDynConfig config = engine.config();
    config.aberrazione_differenziale = false;
    config.deflessione_relativistica = false;
    engine.set_config(config);
    return engine.compute_asteroid_apparent_place(
        time::EpochTDB::from_mjd(time::tt_to_tdb(mjd_tt)), "500");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::fprintf(stderr,
                     "usage: astrometric_position <orbit.eq1> <MJD TT>\n");
        return 1;
    }
    try {
        AstDynEngine engine(examples::full_force_model());
        engine.set_initial_orbit(examples::read_astdys_orbit(argv[1]));
        const auto place = astrometric_place(engine, std::stod(argv[2]));
        print_sexagesimal("RA  (h m s)  ", place.ra.to_deg(), 1.0 / 15.0);
        print_sexagesimal("Dec (d ' \")  ", place.dec.to_deg(), 1.0);
        std::printf("distance      %.9f AU\n", place.dist.to_au());
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "astrometric_position: %s\n", error.what());
        return 1;
    }
}

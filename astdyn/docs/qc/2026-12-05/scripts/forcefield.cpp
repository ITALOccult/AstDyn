// Sensibilita' al modello di forze: .eq1 propagata con due corpi o forze complete, contro Horizons.
#include "ioccultcalc_bridge.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>

static double ang_mas(double ra, double dec, double rh, double dh) {
    double d = std::fmod(ra - rh, 360.0); if (d > 180) d -= 360; if (d < -180) d += 360;
    const double x = d * std::cos(dh * M_PI / 180) * 3.6e6, y = (dec - dh) * 3.6e6;
    return std::hypot(x, y);
}

int main(int argc, char** argv) {
    if (argc < 5) return 2;
    const char *target = argv[1], *eq1p = argv[2], *bsp = argv[3];
    ioc_configure_ephemeris(bsp);
    IOC_Elements eq1; if (ioc_parse_eq1(eq1p, &eq1) != 0) return 1;
    IOC_OccultationConfig full; ioc_default_occultation_config(&full);
    full.include_planets = full.include_asteroids = full.include_moon = 1;
    full.include_earth_j2 = full.include_sun_j2 = full.include_relativity = 1;
    IOC_OccultationConfig two = full;
    two.include_planets = two.include_asteroids = two.include_moon = 0;
    two.include_earth_j2 = two.include_sun_j2 = two.include_relativity = 0; two.include_yarkovsky = 0;
    for (int k = 4; k < argc; ++k) {
        const double t = std::atof(argv[k]);
        double rh, dh, disth;
        if (ioc_horizons_observation(target, t, &rh, &dh, &disth) != 0) { std::printf("MJD %.1f horizons errore\n", t); continue; }
        double r1, d1, s1, r2, d2, s2;
        ioc_astrometric_place(&eq1, t, &two, bsp, &r1, &d1, &s1);
        ioc_astrometric_place(&eq1, t, &full, bsp, &r2, &d2, &s2);
        std::printf("MJD %.1f  due_corpi %.4f\" ddist %+.0f km   completo %.4f\" ddist %+.0f km\n", t,
                    ang_mas(r1, d1, rh, dh) / 1000, (s1 - disth) * 149597870.7,
                    ang_mas(r2, d2, rh, dh) / 1000, (s2 - disth) * 149597870.7);
    }
}

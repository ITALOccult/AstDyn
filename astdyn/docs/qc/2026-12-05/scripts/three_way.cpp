// RA/Dec astrometriche a un istante TDB: Horizons, AstDyn con elementi JPL, AstDyn con .eq1.
#include "ioccultcalc_bridge.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 5) return 2;
    const char *target = argv[1], *eq1p = argv[2], *bsp = argv[3];
    ioc_configure_ephemeris(bsp);
    IOC_Elements eq1; if (ioc_parse_eq1(eq1p, &eq1) != 0) return 1;
    IOC_OccultationConfig cfg; ioc_default_occultation_config(&cfg);
    double a, e, i, n, w, m, p;
    if (ioc_horizons_elements(target, eq1.epoch_mjd_tdb, &a, &e, &i, &n, &w, &m, &p) != 0) return 1;
    IOC_Elements jpl = eq1;
    jpl.semi_major_axis_au = a; jpl.eccentricity = e; jpl.inclination_rad = i * M_PI / 180;
    jpl.longitude_asc_node_rad = n * M_PI / 180; jpl.argument_perihelion_rad = w * M_PI / 180;
    jpl.mean_anomaly_rad = m * M_PI / 180;
    for (int k = 4; k < argc; ++k) {
        const double t = std::atof(argv[k]);
        double rh = 0, dh = 0, sh = 0, rj, dj, sj, re, de, se;
        int ok = -1;
        for (int tr = 0; tr < 3 && ok != 0; ++tr) ok = ioc_horizons_observation(target, t, &rh, &dh, &sh);
        ioc_astrometric_place(&jpl, t, &cfg, bsp, &rj, &dj, &sj);
        ioc_astrometric_place(&eq1, t, &cfg, bsp, &re, &de, &se);
        std::printf("%s %.8f H %d %.9f %.9f %.8f J %.9f %.9f %.8f E %.9f %.9f %.8f\n", target, t, ok,
                    rh, dh, sh, rj, dj, sj, re, de, se);
    }
}

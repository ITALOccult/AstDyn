// La covarianza del fit usata con gli elementi del fit propagati a un'altra
// epoca: il bridge riporta lo stato all'epoca della covarianza. La 1 sigma deve
// essere quella ottenuta con gli elementi all'epoca del fit.
// Uso: fit_cov_propagated eq1 <prefisso>_fit.txt bsp catalogo stella t0 t1 mjd_propagazione
#include "ioccultcalc_bridge.h"
#include <cstdio>
#include <cstdlib>

int main(int argc, char** argv) {
    if (argc < 9) return 2;
    const char *bsp = argv[3], *cat = argv[4];
    const long long star = std::atoll(argv[5]);
    if (ioc_configure_ephemeris(bsp) != 0) return 1;
    IOC_Elements el;
    if (ioc_parse_eq1(argv[1], &el) != 0) return 1;
    FILE* in = std::fopen(argv[2], "r");
    IOC_OccultationConfig cfg;
    ioc_default_occultation_config(&cfg);
    cfg.max_mag_star = 15.0; cfg.min_mag_drop = 0.0; cfg.min_duration_s = 0.0;
    cfg.min_asteroid_diameter_km = 0.0; cfg.max_asteroid_diameter_km = 0.0; cfg.max_gaia_ruwe = 2.0;
    cfg.min_moon_dist = 0.0; cfg.max_moon_phase = 1.0; cfg.filter_daylight = 0;
    cfg.min_sun_altitude = -90.0; cfg.min_object_altitude = -90.0;
    if (std::fscanf(in, "%lf %lf %lf %lf %lf %lf %lf", &el.epoch_mjd_tdb, &el.semi_major_axis_au, &el.eccentricity,
                    &el.inclination_rad, &el.longitude_asc_node_rad, &el.argument_perihelion_rad, &el.mean_anomaly_rad) != 7) return 1;
    for (int i = 0; i < 36; ++i) if (std::fscanf(in, "%lf", &cfg.fit_covariance[i]) != 1) return 1;
    std::fclose(in);
    cfg.covariance_source = IOC_COVARIANCE_FIT;
    cfg.fit_covariance_epoch_mjd_tdb = el.epoch_mjd_tdb;
    static IOC_OccultationEvent events[256];
    for (int pass = 0; pass < 2; ++pass) {
        IOC_Elements used = el;
        if (pass == 1 && ioc_propagate_elements(&el, std::atof(argv[8]), &cfg, bsp, &used) != 0) {
            std::printf("propagazione: %s\n", ioc_error_message()); return 1;
        }
        int count = 0;
        if (ioc_predict_occultation_v2(&used, std::atof(argv[6]), std::atof(argv[7]), &cfg, bsp, cat, events, 256, &count) != 0) {
            std::printf("evento: %s\n", ioc_error_message()); return 1;
        }
        for (int i = 0; i < count; ++i)
            if ((long long)events[i].star_source_id == star)
                std::printf("%s epoca elementi %.3f: imp=%.4f km sigma_trasversale=%.4f km\n",
                            pass ? "propagati" : "del fit  ", used.epoch_mjd_tdb, events[i].impact_parameter_km,
                            events[i].cross_track_sigma_km);
    }
    return 0;
}

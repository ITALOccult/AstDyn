// Monte Carlo della sigma trasversale: ogni orbita campionata dalla covarianza
// del .eq1 (mc_sample_eq1.py) e' propagata con il motore (RKF78, modello di
// forze completo) fino all'evento; si registrano impatto e TCA. La prima riga
// e' l'orbita nominale; prima del ciclo si stampa la sigma lineare del motore.
// Uso: mc_event eq1 bsp catalogo stella t0 t1 campioni.txt
#include "ioccultcalc_bridge.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>

static IOC_OccultationConfig make_config() {
    IOC_OccultationConfig cfg;
    ioc_default_occultation_config(&cfg);
    cfg.max_mag_star = 15.0; cfg.min_mag_drop = 0.0; cfg.min_duration_s = 0.0;
    cfg.min_asteroid_diameter_km = 0.0; cfg.max_asteroid_diameter_km = 0.0;
    cfg.max_gaia_ruwe = 2.0; cfg.min_moon_dist = 0.0; cfg.max_moon_phase = 1.0;
    cfg.filter_daylight = 0; cfg.min_sun_altitude = -90.0; cfg.min_object_altitude = -90.0;
    cfg.max_obs_dist_km = 0.0;
    return cfg;
}

static bool find_event(const IOC_Elements& el, const IOC_OccultationConfig& cfg, const char* bsp, const char* cat,
                       long long star, double t0, double t1, IOC_OccultationEvent& found) {
    static IOC_OccultationEvent events[256];
    int count = 0;
    if (ioc_predict_occultation_v2(&el, t0, t1, &cfg, bsp, cat, events, 256, &count) != 0) return false;
    for (int i = 0; i < count; ++i)
        if ((long long)events[i].star_source_id == star) { found = events[i]; return true; }
    return false;
}

int main(int argc, char** argv) {
    if (argc < 8) { std::fprintf(stderr, "uso: eq1 bsp cat star t0 t1 campioni\n"); return 2; }
    const char *eq1_path = argv[1], *bsp = argv[2], *cat = argv[3];
    const long long star = std::atoll(argv[4]);
    const double t0 = std::atof(argv[5]), t1 = std::atof(argv[6]);
    if (ioc_configure_ephemeris(bsp) != 0) { std::fprintf(stderr, "bsp: %s\n", ioc_error_message()); return 1; }
    IOC_Elements el;
    if (ioc_parse_eq1(eq1_path, &el) != 0) { std::fprintf(stderr, "eq1: %s\n", ioc_error_message()); return 1; }
    IOC_OccultationConfig cfg = make_config();
    IOC_OccultationEvent ev;
    std::snprintf(cfg.covariance_eq1, sizeof(cfg.covariance_eq1), "%s", eq1_path);
    if (find_event(el, cfg, bsp, cat, star, t0, t1, ev))
        std::printf("lineare imp=%.4f km sigma_trasversale=%.4f km\n", ev.impact_parameter_km, ev.cross_track_sigma_km);
    cfg.covariance_eq1[0] = '\0';
    std::printf("eq1 a=%.15g e=%.15g i=%.15g node=%.15g peri=%.15g M=%.15g epoca=%.6f\n", el.semi_major_axis_au,
                el.eccentricity, el.inclination_rad, el.longitude_asc_node_rad, el.argument_perihelion_rad,
                el.mean_anomaly_rad, el.epoch_mjd_tdb);
    FILE* samples = std::fopen(argv[7], "r");
    if (!samples) return 1;
    IOC_Elements s = el;
    for (int k = 0; std::fscanf(samples, "%lf %lf %lf %lf %lf %lf", &s.semi_major_axis_au, &s.eccentricity,
                                &s.inclination_rad, &s.longitude_asc_node_rad, &s.argument_perihelion_rad,
                                &s.mean_anomaly_rad) == 6; ++k) {
        if (find_event(s, cfg, bsp, cat, star, t0, t1, ev))
            std::printf("campione %d t_ca=%.9f imp=%.4f\n", k, ev.t_ca_mjd, ev.impact_parameter_km);
        else
            std::printf("campione %d nessun_evento\n", k);
        std::fflush(stdout);
    }
    std::fclose(samples);
    return 0;
}

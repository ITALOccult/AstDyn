// Traccia d'ombra a terra (centro, bordi, 1 sigma) dell'evento del 2026-12-25
// con elementi JPL: serve a misurare l'effetto di nutazione e moto polare.
// Uso: event_path target eq1 bsp catalogo stella t0 t1
#include "ioccultcalc_bridge.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static void run(const char* label, const IOC_Elements& el, const IOC_OccultationConfig& cfg,
                const char* bsp, const char* cat, long long star, double t0, double t1) {
    static IOC_OccultationEvent events[256];
    int count = 0;
    if (ioc_predict_occultation_v2(&el, t0, t1, &cfg, bsp, cat, events, 256, &count) != 0) {
        std::printf("%s: errore %s\n", label, ioc_error_message());
        return;
    }
    for (int i = 0; i < count; ++i) {
        const IOC_OccultationEvent& e = events[i];
        if ((long long)e.star_source_id != star) continue;
        std::printf("evento t_ca=%.9f MJD imp=%.4f km v=%.4f km/s\n", e.t_ca_mjd, e.impact_parameter_km, e.shadow_velocity_km_s);
        static IOC_PathPoint points[20000];
        int n = 0; double width_km = 0.0;
        if (ioc_compute_shadow_path_full(&el, e.t_ca_mjd, e.star_source_id, &cfg, bsp, cat, points, 20000, &n, &width_km) != 0) {
            std::printf("traccia: errore %s\n", ioc_error_message());
            return;
        }
        for (int k = 0; k < n; ++k)
            std::printf("punto %d %d %.9f %.9f\n", k, points[k].kind, points[k].lat_deg, points[k].lon_deg);
    }
}

int main(int argc, char** argv) {
    if (argc < 8) { std::fprintf(stderr, "uso: target eq1 bsp cat star t0 t1\n"); return 2; }
    const char *target = argv[1], *eq1p = argv[2], *bsp = argv[3], *cat = argv[4];
    const long long star = std::atoll(argv[5]);
    const double t0 = std::atof(argv[6]), t1 = std::atof(argv[7]);
    if (ioc_configure_ephemeris(bsp) != 0) { std::fprintf(stderr, "bsp: %s\n", ioc_error_message()); return 1; }
    IOC_Elements eq1;
    if (ioc_parse_eq1(eq1p, &eq1) != 0) { std::fprintf(stderr, "eq1: %s\n", ioc_error_message()); return 1; }
    IOC_OccultationConfig cfg;
    ioc_default_occultation_config(&cfg);
    cfg.max_mag_star = 15.0; cfg.min_mag_drop = 0.0; cfg.min_duration_s = 0.0;
    cfg.min_asteroid_diameter_km = 0.0; cfg.max_asteroid_diameter_km = 0.0;
    cfg.max_gaia_ruwe = 2.0; cfg.min_moon_dist = 0.0; cfg.max_moon_phase = 1.0;
    cfg.filter_daylight = 0; cfg.min_sun_altitude = -90.0; cfg.min_object_altitude = -90.0;
    cfg.max_obs_dist_km = 0.0;
    std::snprintf(cfg.covariance_eq1, sizeof(cfg.covariance_eq1), "%s", eq1p);
    std::fprintf(stderr, "config: planets=%d asteroids=%d rel=%d moon=%d J2E=%d J2S=%d integ=%d step=%g tol=%g ast_spk='%s'\n",
                cfg.include_planets, cfg.include_asteroids, cfg.include_relativity, cfg.include_moon,
                cfg.include_earth_j2, cfg.include_sun_j2, cfg.integrator_type, cfg.step_size, cfg.tolerance,
                cfg.asteroid_ephemeris_file);
    double a, e, i, n, w, m, p;
    if (ioc_horizons_elements(target, eq1.epoch_mjd_tdb, &a, &e, &i, &n, &w, &m, &p) != 0) {
        std::fprintf(stderr, "JPL: %s\n", ioc_error_message()); return 1;
    }
    IOC_Elements jpl = eq1;
    jpl.semi_major_axis_au = a; jpl.eccentricity = e;
    jpl.inclination_rad = i * M_PI / 180; jpl.longitude_asc_node_rad = n * M_PI / 180;
    jpl.argument_perihelion_rad = w * M_PI / 180; jpl.mean_anomaly_rad = m * M_PI / 180;
    run("elementi JPL", jpl, cfg, bsp, cat, star, t0, t1);
    return 0;
}

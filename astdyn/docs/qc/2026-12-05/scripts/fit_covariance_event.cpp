// Covarianza del nostro fit (osservazioni .rwo di AstDyS) contro covarianza .eq1:
// statistiche del fit, elementi e covarianza del fit, 1 sigma trasversale
// dell'evento con le due origini. Scrive gli elementi e la covarianza del fit in
// <prefisso>_fit.txt per la verifica a differenze finite.
// Uso: fit_covariance_event eq1 rwo bsp catalogo stella t0 t1 prefisso ObsCodes.txt [astdys]
// Con "astdys" il fit e' quello "come AstDyS" (selezione e pesi del .rwo).
#include "ioccultcalc_bridge.h"
#include <cstdio>
#include <cstdlib>
#include <string>

static IOC_OccultationConfig event_config() {
    IOC_OccultationConfig cfg;
    ioc_default_occultation_config(&cfg);
    cfg.max_mag_star = 15.0; cfg.min_mag_drop = 0.0; cfg.min_duration_s = 0.0;
    cfg.min_asteroid_diameter_km = 0.0; cfg.max_asteroid_diameter_km = 0.0;
    cfg.max_gaia_ruwe = 2.0; cfg.min_moon_dist = 0.0; cfg.max_moon_phase = 1.0;
    cfg.filter_daylight = 0; cfg.min_sun_altitude = -90.0; cfg.min_object_altitude = -90.0;
    return cfg;
}

static void print_event(const char* label, const IOC_Elements& el, const IOC_OccultationConfig& cfg,
                        const char* bsp, const char* cat, long long star, double t0, double t1) {
    static IOC_OccultationEvent events[256];
    int count = 0;
    if (ioc_predict_occultation_v2(&el, t0, t1, &cfg, bsp, cat, events, 256, &count) != 0) {
        std::printf("%s: errore %s\n", label, ioc_error_message());
        return;
    }
    for (int i = 0; i < count; ++i)
        if ((long long)events[i].star_source_id == star)
            std::printf("%-22s t_ca=%.9f imp=%.4f km sigma_trasversale=%.4f km\n", label, events[i].t_ca_mjd,
                        events[i].impact_parameter_km, events[i].cross_track_sigma_km);
}

int main(int argc, char** argv) {
    if (argc < 10) { std::fprintf(stderr, "uso: eq1 rwo bsp cat star t0 t1 prefisso ObsCodes.txt\n"); return 2; }
    const char *eq1 = argv[1], *rwo = argv[2], *bsp = argv[3], *cat = argv[4];
    const long long star = std::atoll(argv[5]);
    const double t0 = std::atof(argv[6]), t1 = std::atof(argv[7]);
    if (ioc_configure_ephemeris(bsp) != 0) return 1;
    std::printf("codici osservatori %d\n", ioc_load_observatory_codes(argv[9]));
    IOC_Elements el;
    if (ioc_parse_eq1(eq1, &el) != 0) return 1;
    IOC_OccultationConfig fit_config;
    ioc_default_occultation_config(&fit_config);
    fit_config.fit_astdys_mode = (argc > 10 && std::string(argv[10]) == "astdys") ? 1 : 0;
    std::printf("modo fit: %s\n", fit_config.fit_astdys_mode ? "come AstDyS" : "default dell'app");
    IOC_FitResult fit{};
    if (ioc_fit_orbit(&el, rwo, &fit_config, bsp, 0.0, &fit) != 0) { std::printf("fit: %s\n", ioc_error_message()); return 1; }
    std::printf("fit successo=%d convergente=%d iterazioni=%d osservazioni=%d scartate=%d rms=%.4f\" (RA %.4f, Dec %.4f)\n",
                fit.success, fit.converged, fit.num_iterations, fit.num_observations, fit.num_rejected,
                fit.rms_total_arcsec, fit.rms_ra_arcsec, fit.rms_dec_arcsec);
    std::printf("chi2=%.3f gradi_di_liberta=%d chi2_ridotto=%.4f messaggio=%s\n", fit.chi_squared,
                fit.degrees_of_freedom, fit.reduced_chi_squared, fit.message);
    IOC_Elements fitted = el;
    fitted.epoch_mjd_tdb = fit.epoch_mjd_tdb; fitted.semi_major_axis_au = fit.semi_major_axis_au;
    fitted.eccentricity = fit.eccentricity; fitted.inclination_rad = fit.inclination_rad;
    fitted.longitude_asc_node_rad = fit.longitude_asc_node_rad;
    fitted.argument_perihelion_rad = fit.argument_perihelion_rad; fitted.mean_anomaly_rad = fit.mean_anomaly_rad;
    char path[1024];
    std::snprintf(path, sizeof(path), "%s_fit.txt", argv[8]);
    FILE* out = std::fopen(path, "w");
    std::fprintf(out, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", fitted.epoch_mjd_tdb, fitted.semi_major_axis_au,
                 fitted.eccentricity, fitted.inclination_rad, fitted.longitude_asc_node_rad,
                 fitted.argument_perihelion_rad, fitted.mean_anomaly_rad);
    for (int i = 0; i < 36; ++i) std::fprintf(out, "%.17g%c", fit.covariance[i], i % 6 == 5 ? '\n' : ' ');
    std::fclose(out);

    IOC_OccultationConfig cfg = event_config();
    std::snprintf(cfg.covariance_eq1, sizeof(cfg.covariance_eq1), "%s", eq1);
    print_event("orbita .eq1, cov .eq1", el, cfg, bsp, cat, star, t0, t1);
    cfg.covariance_source = IOC_COVARIANCE_FIT;
    for (int i = 0; i < 36; ++i) cfg.fit_covariance[i] = fit.covariance[i];
    cfg.fit_covariance_epoch_mjd_tdb = fit.epoch_mjd_tdb;
    print_event("orbita fit, cov fit", fitted, cfg, bsp, cat, star, t0, t1);
    for (int i = 0; i < 36; ++i) cfg.fit_covariance[i] = fit.covariance[i] * fit.reduced_chi_squared;
    print_event("orbita fit, cov*chi2r", fitted, cfg, bsp, cat, star, t0, t1);
    return 0;
}

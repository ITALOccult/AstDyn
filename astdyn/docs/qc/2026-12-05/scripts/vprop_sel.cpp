// Test di propagazione contro JPL Horizons.
//
// Si parte dagli elementi osculatori che JPL pubblica all'epoca E, si propaga
// con il nostro motore fino a T e si confronta con gli elementi osculatori che
// JPL pubblica a T. Le condizioni iniziali sono quindi le stesse: lo scarto
// misura solo la propagazione (integratore + modello di forze).
//
// Uso:
//   validation_propagation <target> <eq1> <bsp> <integrator> <mjd...>
//     target      designazione per Horizons (es. 9091)
//     integrator  1 = RKF78 (default dell'app), 4 = Gauss, 5 = Radau
#include "ioccultcalc_bridge.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {

constexpr double AU_KM = 149597870.7;
constexpr double MAS_PER_RAD = 206264806.247;

double mod360(double x) {
    x = std::fmod(x, 360.0);
    return x < 0.0 ? x + 360.0 : x;
}

double signedDeltaDeg(double a, double b) {
    double d = mod360(a) - mod360(b);
    if (d > 180.0) d -= 360.0;
    if (d < -180.0) d += 360.0;
    return d;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 6) {
        std::fprintf(stderr,
                     "uso: %s <target> <eq1> <bsp> <integrator> <mjd> [mjd...]\n",
                     argv[0]);
        return 2;
    }
    const char* target_name = argv[1];
    const char* eq1_path = argv[2];
    const char* bsp = argv[3];
    const int integrator = std::atoi(argv[4]);

    if (ioc_configure_ephemeris(bsp) != 0) {
        std::fprintf(stderr, "bsp: %s\n", ioc_error_message());
        return 1;
    }
    IOC_Elements eq1;
    if (ioc_parse_eq1(eq1_path, &eq1) != 0) {
        std::fprintf(stderr, "eq1: %s\n", ioc_error_message());
        return 1;
    }

    IOC_OccultationConfig config;
    ioc_default_occultation_config(&config);
    config.integrator_type = integrator;
    config.include_planets = 1;
    config.include_asteroids = 1;
    config.include_moon = 1;
    config.include_earth_j2 = 1;
    config.include_sun_j2 = 1; if (const char* f = std::getenv("AST_SPK")) std::snprintf(config.asteroid_ephemeris_file, sizeof(config.asteroid_ephemeris_file), "%s", f); if (const char* n = std::getenv("AST_COUNT")) config.asteroid_perturber_count = std::atoi(n);
    config.include_relativity = 1;

    const double epoch = eq1.epoch_mjd_tdb;
    double a = 0.0, e = 0.0, inc = 0.0, node = 0.0, peri = 0.0, mean = 0.0, period = 0.0;
    if (ioc_horizons_elements(target_name, epoch, &a, &e, &inc, &node, &peri, &mean,
                              &period) != 0) {
        std::fprintf(stderr, "elementi JPL all'epoca: %s\n", ioc_error_message());
        return 1;
    }
    IOC_Elements jpl = eq1;
    jpl.semi_major_axis_au = a;
    jpl.eccentricity = e;
    jpl.inclination_rad = inc * M_PI / 180.0;
    jpl.longitude_asc_node_rad = node * M_PI / 180.0;
    jpl.argument_perihelion_rad = peri * M_PI / 180.0;
    jpl.mean_anomaly_rad = mean * M_PI / 180.0;

    std::printf("target %s\teq1 modificato %s\telementi di partenza da JPL @MJD %.4f\n",
                target_name, eq1_path, epoch);

    for (int k = 5; k < argc; ++k) {
        const double t = std::atof(argv[k]);

        IOC_Elements propagated;
        if (ioc_propagate_elements(&jpl, t, &config, bsp, &propagated) != 0) {
            std::fprintf(stderr, "propagazione a %.4f: %s\n", t, ioc_error_message());
            continue;
        }
        double a2 = 0.0, e2 = 0.0, i2 = 0.0, n2 = 0.0, p2 = 0.0, m2 = 0.0, per2 = 0.0;
        if (ioc_horizons_elements(target_name, t, &a2, &e2, &i2, &n2, &p2, &m2, &per2) != 0) {
            std::fprintf(stderr, "elementi JPL a %.4f: %s\n", t, ioc_error_message());
            continue;
        }

        const double our_i = propagated.inclination_rad * 180.0 / M_PI;
        const double our_n = mod360(propagated.longitude_asc_node_rad * 180.0 / M_PI);
        const double our_p = mod360(propagated.argument_perihelion_rad * 180.0 / M_PI);
        const double our_m = mod360(propagated.mean_anomaly_rad * 180.0 / M_PI);

        // Posizione: differenza fra le due orbite a T, misurata con lo stesso
        // motore (a T l'elemento è già l'istante, nessuna propagazione extra).
        IOC_State ours_state, ref_state;
        ioc_propagate(&propagated, t, &ours_state);
        IOC_Elements ref = jpl;
        ref.semi_major_axis_au = a2;
        ref.eccentricity = e2;
        ref.inclination_rad = i2 * M_PI / 180.0;
        ref.longitude_asc_node_rad = n2 * M_PI / 180.0;
        ref.argument_perihelion_rad = p2 * M_PI / 180.0;
        ref.mean_anomaly_rad = m2 * M_PI / 180.0;
        ref.epoch_mjd_tdb = t;
        ioc_propagate(&ref, t, &ref_state);

        const double dx = (ours_state.x_au - ref_state.x_au) * AU_KM;
        const double dy = (ours_state.y_au - ref_state.y_au) * AU_KM;
        const double dz = (ours_state.z_au - ref_state.z_au) * AU_KM;
        const double km = std::sqrt(dx * dx + dy * dy + dz * dz);

        double ra = 0.0, dec = 0.0, distance = 0.0;
        ioc_astrometric_place(&jpl, t, &config, bsp, &ra, &dec, &distance);
        const double mas = distance > 0.0 ? km / (distance * AU_KM) * MAS_PER_RAD : 0.0;

        std::printf(
            "dt %+4.0f d | MJD %.4f | da %+9.3e AU | de %+9.3e | di %+7.4f\" | "
            "dO %+8.4f\" | dw %+8.4f\" | dM %+8.4f\" | dlambda %+8.4f\" | "
            "%5.1f km | %6.2f mas | d %.4f AU\n",
            t - epoch, t, propagated.semi_major_axis_au - a2,
            propagated.eccentricity - e2, (our_i - i2) * 3600.0,
            (our_n - n2) * 3600.0, (our_p - p2) * 3600.0, (our_m - m2) * 3600.0,
            signedDeltaDeg(our_n + our_p + our_m, n2 + p2 + m2) * 3600.0,
            km, mas, distance);
    }
    return 0;
}

#ifndef ASTDYN_PROPAGATOR_SETTINGS_HPP
#define ASTDYN_PROPAGATOR_SETTINGS_HPP

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/IOCConfig.hpp"

#include <string>
#include <vector>

namespace astdyn::propagation {

/// Which bodies pull besides the Sun.
struct PerturberSettings {
    bool include_planets = true;
    bool include_moon = true;
    bool include_asteroids = true;
    std::vector<int> include_asteroids_list = {};
    std::vector<int> exclude_asteroids_list = {};
};

/// Which set of asteroids pulls when no list is given.
struct AsteroidSetSettings {
    /// > 0: the N most massive DE441 perturbers (De441Perturbers.hpp) instead
    /// of the default set; ignored when include_asteroids_list is given.
    int asteroid_count = 0;
    bool use_default_asteroid_set = true;
    bool use_default_30_set = false;
};

/// Inner planets of the N-body perturbation.
struct InnerPlanetSwitches {
    bool perturb_mercury = true;
    bool perturb_venus = true;
    bool perturb_earth = true;
    bool perturb_mars = true;
};

/// Outer planets of the N-body perturbation.
struct OuterPlanetSwitches {
    bool perturb_jupiter = true;
    bool perturb_saturn = true;
    bool perturb_uranus = true;
    bool perturb_neptune = true;
};

/// Central body, post-Newtonian terms and oblateness.
struct RelativitySettings {
    double central_body_gm = constants::GMS;

    bool include_relativity = true;
    double ppn_beta = 1.0;
    double ppn_gamma = 1.0;

    bool include_earth_j2 = true;
    bool include_sun_j2 = true;
};

/// Asteroid ephemeris and frame of the integration.
struct IntegrationFrameSettings {
    std::string asteroid_ephemeris_file = "";

    bool integrate_in_ecliptic = true;
};

/// Accelerations A1, A2, A3 of the Yarkovsky effect.
struct NonGravitationalSettings {
    /// Non-gravitational acceleration in the Marsden form used by JPL
    /// Horizons/SBDB: a = g(r) (A1 r_hat + A2 t_hat + A3 n_hat), A1..A3 in
    /// AU/day^2, g(r) = ALN (r/R0)^-NM (1 + (r/R0)^NN)^-NK. The defaults are
    /// the asteroid law of the SBDB solutions (R0 = 1 AU, ALN = 1, NM = 2, NK =
    /// 0, i.e. g = (1 AU/r)^2); for comets SBDB publishes its own constants.
    bool include_yarkovsky = false;
    double yarkovsky_a1 = 0.0;
    double yarkovsky_a2 = 0.0;
    double yarkovsky_a3 = 0.0;
};

/// Law g(r) of Marsden for A1, A2, A3.
struct NonGravitationalLaw {
    double nongrav_r0_au = 1.0;
    double nongrav_aln = 1.0;
    double nongrav_nm = 2.0;
    double nongrav_nn = 0.0;
    double nongrav_nk = 0.0;
};

struct PropagatorSettings : PerturberSettings,
                            AsteroidSetSettings,
                            InnerPlanetSwitches,
                            OuterPlanetSwitches,
                            RelativitySettings,
                            IntegrationFrameSettings,
                            NonGravitationalSettings,
                            NonGravitationalLaw {
    /// Solar radiation pressure, radial: a = Cr * (A/m) * P(1 AU) * (1 AU /
    /// r)^2. Horizons' AMRAT assumes total absorption (Cr = 1); with
    /// reflectivity rho, Cr = 1 + rho.
    bool include_radiation_pressure = false;
    double srp_area_to_mass_m2_kg = 0.0;
    double srp_reflectivity_coefficient = 1.0;

    bool baricentric_integration = false;

    static PropagatorSettings from_config(const core::IOCConfig& cfg) {
        PropagatorSettings s;
        s.read_asteroids(cfg);
        s.read_planets(cfg);
        s.read_relativity_and_oblateness(cfg);
        s.read_non_gravitational(cfg);
        s.read_integration_frame(cfg);
        return s;
    }

private:
    void read_asteroids(const core::IOCConfig& cfg) {
        include_planets = cfg.get<bool>("physics.planets", include_planets);
        include_moon = cfg.get<bool>("physics.moon", include_moon);
        include_asteroids =
            cfg.get<bool>("physics.asteroids.enabled", include_asteroids);
        use_default_30_set =
            cfg.get<bool>("physics.asteroids.use_30_set", use_default_30_set);
        // Lista esplicita di asteroidi perturbatori (NAIF/numero): se presente,
        // sovrascrive il set di default. Es. physics.asteroids.list: [1, 4,
        // 10]. Attiva anche include_asteroids e disattiva il set di default,
        // cosi' "la lista che dai e' la lista che usi".
        if (!cfg.has("physics.asteroids.list")) return;
        include_asteroids_list =
            cfg.get<std::vector<int>>("physics.asteroids.list", {});
        if (include_asteroids_list.empty()) return;
        include_asteroids = true;
        use_default_asteroid_set = false;
        use_default_30_set = false;
    }

    void read_planets(const core::IOCConfig& cfg) {
        perturb_mercury = cfg.get<bool>("physics.mercury", perturb_mercury);
        perturb_venus = cfg.get<bool>("physics.venus", perturb_venus);
        perturb_earth = cfg.get<bool>("physics.earth", perturb_earth);
        perturb_mars = cfg.get<bool>("physics.mars", perturb_mars);
        perturb_jupiter = cfg.get<bool>("physics.jupiter", perturb_jupiter);
        perturb_saturn = cfg.get<bool>("physics.saturn", perturb_saturn);
        perturb_uranus = cfg.get<bool>("physics.uranus", perturb_uranus);
        perturb_neptune = cfg.get<bool>("physics.neptune", perturb_neptune);
    }

    void read_relativity_and_oblateness(const core::IOCConfig& cfg) {
        include_relativity =
            cfg.get<bool>("physics.relativity", include_relativity);
        ppn_beta = cfg.get<double>("physics.ppn_beta", ppn_beta);
        ppn_gamma = cfg.get<double>("physics.ppn_gamma", ppn_gamma);
        include_earth_j2 = cfg.get<bool>("physics.earth_j2", include_earth_j2);
        include_sun_j2 = cfg.get<bool>("physics.sun_j2", include_sun_j2);
    }

    void read_non_gravitational(const core::IOCConfig& cfg) {
        include_yarkovsky =
            cfg.get<bool>("physics.yarkovsky.enabled", include_yarkovsky);
        yarkovsky_a1 = cfg.get<double>("physics.yarkovsky.a1", yarkovsky_a1);
        yarkovsky_a2 = cfg.get<double>("physics.yarkovsky.a2", yarkovsky_a2);
        yarkovsky_a3 = cfg.get<double>("physics.yarkovsky.a3", yarkovsky_a3);
        include_radiation_pressure = cfg.get<bool>(
            "physics.radiation_pressure.enabled", include_radiation_pressure);
        srp_area_to_mass_m2_kg = cfg.get<double>(
            "physics.radiation_pressure.area_to_mass", srp_area_to_mass_m2_kg);
        srp_reflectivity_coefficient = cfg.get<double>(
            "physics.radiation_pressure.cr", srp_reflectivity_coefficient);
    }

    void read_integration_frame(const core::IOCConfig& cfg) {
        baricentric_integration =
            cfg.get<bool>("integrator.barycentric", baricentric_integration);
        integrate_in_ecliptic =
            cfg.get<bool>("integrator.ecliptic_frame", integrate_in_ecliptic);
    }
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATOR_SETTINGS_HPP
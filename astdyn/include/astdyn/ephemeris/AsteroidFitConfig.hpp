// AsteroidFitConfig.hpp
// Configuration structure for AsteroidFitter, supporting local files and URLs.

#ifndef ASTDYN_EPHEMERIS_ASTEROIDFITCONFIG_HPP
#define ASTDYN_EPHEMERIS_ASTEROIDFITCONFIG_HPP

#include "astdyn/ephemeris/EphemerisConstants.hpp"
#include <cstring>
#include <string>
#include <vector>
#include <optional>
#include <fstream>
#include <stdexcept>
#include <nlohmann/json.hpp>
#include "astdyn/time/epoch.hpp"

namespace astdyn {
namespace ephemeris {

/**
 * @brief Simple public Keplerian elements used for JSON configuration.
 *
 * Public members match the test expectations (a, e, i, Omega, omega, M).
 */
struct SimpleKeplerianElements {
    double a = 0.0;        // semi-major axis (AU)
    double e = 0.0;        // eccentricity
    double i = 0.0;        // inclination (rad)
    double Omega = 0.0;    // longitude of ascending node (rad)
    double omega = 0.0;    // argument of periapsis (rad)
    double M = 0.0;        // mean anomaly (rad)
    time::EpochTDB epoch;  // Epoch of elements
};

/// Ephemerides and tables of the propagation engine.
struct EngineEphemerides {
    std::string ephemeris_file;
    std::string asteroid_ephemeris_file;
    std::string catalog_bias_file;  // path to CSV file

    // Asteroid Model Mode: "none", "major_17" (Internal/Analytical), "full_300"
    // (External SPK)
    std::string asteroid_mode = "major_17";
};

/// Kinds of perturbations of the propagation engine.
struct EngineForces {
    bool include_planets = true;
    bool include_relativity = false;  // GR
    bool include_moon = true;
};

/// Inner planets that perturb, if include_planets is true.
struct EngineInnerPlanets {
    // Detailed Planetary Perturbations (if include_planets is true)
    bool perturb_mercury = true;
    bool perturb_venus = true;
    bool perturb_earth = true;
    bool perturb_mars = true;
};

/// Outer planets that perturb, if include_planets is true.
struct EngineOuterPlanets {
    bool perturb_jupiter = true;
    bool perturb_saturn = true;
    bool perturb_uranus = true;
    bool perturb_neptune = true;
    bool perturb_pluto = false;
};

/// Integrator of the propagation engine.
struct EngineIntegration {
    std::string integrator_type = "RKF78";
    double initial_step_size = FIT_INITIAL_STEP_DAYS;
    double tolerance = FIT_TOLERANCE;
};

/**
 * @brief Configuration for the propagation engine.
 */
struct EngineConfig : EngineEphemerides,
                      EngineForces,
                      EngineInnerPlanets,
                      EngineOuterPlanets,
                      EngineIntegration {
    // Non-Gravitational Forces
    bool include_yarkovsky = false;
    double yarkovsky_a2 = 0.0;

    // Differential Correction (Carpentry)
    double outlier_max_sigma = FIT_OUTLIER_MAX_SIGMA;
    double outlier_min_sigma = FIT_OUTLIER_MIN_SIGMA;
};

/// Files and addresses read and written by an asteroid fit.
struct AsteroidFitFiles {
    // Local file paths (optional). Empty string means not provided.
    std::string eq1_file;
    std::string rwo_file;
    std::string oop_file;  // optional configuration for AstDyn engine

    // URLs for remote resources (optional). If set, the file will be fetched.
    std::string eq1_url;
    std::string rwo_url;

    // Output file (optional) for saving results
    std::string output_file;
};

/**
 * @brief Configuration for the high‑precision asteroid fitting workflow.
 */
struct AsteroidFitConfig : AsteroidFitFiles {
    // Engine configuration (overrides defaults and oop_file if specified)
    EngineConfig engine_config;

    // Orbital elements to use when files are not supplied.
    SimpleKeplerianElements orbit;

    // Observation epochs. Used when no .rwo file is supplied.
    std::vector<time::EpochUTC> t_observations;

    // Output frame: true = Equatorial J2000, false = Ecliptic J2000.
    bool output_equatorial = true;
};

/// Per-planet perturbation switches from JSON.
inline void read_perturbers(const nlohmann::json& ec, EngineConfig& c) {
    c.perturb_mercury = ec.value("perturb_mercury", c.perturb_mercury);
    c.perturb_venus = ec.value("perturb_venus", c.perturb_venus);
    c.perturb_earth = ec.value("perturb_earth", c.perturb_earth);
    c.perturb_mars = ec.value("perturb_mars", c.perturb_mars);
    c.perturb_jupiter = ec.value("perturb_jupiter", c.perturb_jupiter);
    c.perturb_saturn = ec.value("perturb_saturn", c.perturb_saturn);
    c.perturb_uranus = ec.value("perturb_uranus", c.perturb_uranus);
    c.perturb_neptune = ec.value("perturb_neptune", c.perturb_neptune);
    c.perturb_pluto = ec.value("perturb_pluto", c.perturb_pluto);
}

/// Engine settings from JSON; a missing key keeps the EngineConfig default.
inline EngineConfig parse_engine_config(const nlohmann::json& ec) {
    EngineConfig c;
    c.ephemeris_file = ec.value("ephemeris_file", c.ephemeris_file);
    c.asteroid_ephemeris_file =
        ec.value("asteroid_ephemeris_file", c.asteroid_ephemeris_file);
    c.catalog_bias_file = ec.value("catalog_bias_file", c.catalog_bias_file);
    c.asteroid_mode = ec.value("asteroid_mode", c.asteroid_mode);
    c.include_planets = ec.value("include_planets", c.include_planets);
    c.include_relativity = ec.value("include_relativity", c.include_relativity);
    c.include_moon = ec.value("include_moon", c.include_moon);
    read_perturbers(ec, c);
    c.include_yarkovsky = ec.value("include_yarkovsky", c.include_yarkovsky);
    c.yarkovsky_a2 = ec.value("yarkovsky_a2", c.yarkovsky_a2);
    c.outlier_max_sigma = ec.value("outlier_max_sigma", c.outlier_max_sigma);
    c.outlier_min_sigma = ec.value("outlier_min_sigma", c.outlier_min_sigma);
    c.integrator_type = ec.value("integrator_type", c.integrator_type);
    c.initial_step_size = ec.value("initial_step_size", c.initial_step_size);
    c.tolerance = ec.value("tolerance", c.tolerance);
    return c;
}

/// Initial orbit from JSON; missing elements are zero.
inline SimpleKeplerianElements parse_initial_orbit(const nlohmann::json& orb) {
    SimpleKeplerianElements orbit;
    orbit.a = orb.value("a", 0.0);
    orbit.e = orb.value("e", 0.0);
    orbit.i = orb.value("i", 0.0);
    orbit.Omega = orb.value("Omega", 0.0);
    orbit.omega = orb.value("omega", 0.0);
    orbit.M = orb.value("M", 0.0);
    orbit.epoch = time::EpochTDB::from_mjd(orb.value("epoch_mjd_tdb", 0.0));
    return orbit;
}

/// Reads a JSON file into a JSON document.
inline nlohmann::json read_json_file(const std::string& config_file) {
    std::ifstream f(config_file);
    if (!f.is_open()) {
        throw std::runtime_error("Could not open config file: " + config_file);
    }
    nlohmann::json j;
    f >> j;
    return j;
}

/// Input and output file paths from JSON.
inline void read_paths(const nlohmann::json& j, AsteroidFitConfig& config) {
    if (j.contains("eq1_file")) config.eq1_file = j["eq1_file"];
    if (j.contains("rwo_file")) config.rwo_file = j["rwo_file"];
    if (j.contains("oop_file")) config.oop_file = j["oop_file"];
    if (j.contains("output_file")) config.output_file = j["output_file"];
}

/// Loads the fitting workflow configuration from a JSON file.
inline AsteroidFitConfig loadAsteroidFitConfig(const std::string& config_file) {
    AsteroidFitConfig config;
    const nlohmann::json j = read_json_file(config_file);
    read_paths(j, config);
    if (j.contains("mjd_observations")) {
        for (double mjd : j["mjd_observations"].get<std::vector<double>>())
            config.t_observations.push_back(time::EpochUTC::from_mjd(mjd));
    }
    if (j.contains("initial_orbit"))
        config.orbit = parse_initial_orbit(j["initial_orbit"]);
    config.output_equatorial = j.value("output_equatorial", true);
    if (j.contains("engine_config"))
        config.engine_config = parse_engine_config(j["engine_config"]);
    return config;
}

}  // namespace ephemeris
}  // namespace astdyn

#endif  // ASTDYN_EPHEMERIS_ASTEROIDFITCONFIG_HPP

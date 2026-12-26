/**
 * @file astdyn_main.cpp
 * @brief Main AstDyn program - orbit determination from observations
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 *
 * This program replicates the functionality of the original Fortran orbit
 * fitting software:
 * - Reads optical observations (MPC format)
 * - Performs orbit determination via differential correction
 * - Generates ephemeris
 * - Analyzes close approaches
 * - Exports results
 */

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn_main_constants.hpp"

using namespace astdyn;
using namespace astdyn_main;

namespace {

/// Files read and written.
struct FileOptions {
    std::string obs_file;                  ///< Observations file
    std::string output_prefix = "astdyn";  ///< Output file prefix
};

    /// Initial orbit: epoch, size and shape.
    struct OrbitOptions {
        bool have_initial_orbit = false;
        double epoch_mjd = DEFAULT_EPOCH_MJD;
        double a = DEFAULT_A_AU;
        double e = DEFAULT_E;
    };

    /// Initial orbit: orientation and anomaly.
    struct OrbitAngleOptions {
        double i_deg = DEFAULT_I_DEG;
        double omega_deg = DEFAULT_OMEGA_DEG;
        double Omega_deg = DEFAULT_NODE_DEG;
        double M_deg = DEFAULT_M_DEG;
    };

    /// Ephemeris to compute.
    struct EphemerisOptions {
        // Settings
        bool compute_ephemeris = true;
        double ephem_start = 0.0;
        double ephem_end = 0.0;
        double ephem_step = DEFAULT_EPHEMERIS_STEP_DAYS;
    };

    /// Close approaches and MOID.
    struct ApproachOptions {
        bool find_close_approaches = true;
        double ca_start = 0.0;
        double ca_end = 0.0;

        bool compute_moid = false;
        int moid_planet = DEFAULT_MOID_PLANET;
    };

    /// Command line of the program.
    struct ProgramOptions : FileOptions,
                            OrbitOptions,
                            OrbitAngleOptions,
                            EphemerisOptions,
                            ApproachOptions {
        bool verbose = true;
        int max_iterations = DEFAULT_MAX_ITERATIONS;
        double tolerance = DEFAULT_TOLERANCE;
    };

/// An option followed by value_count values.
struct ValueOption {
    const char* name;
    int value_count;
    void (*apply)(ProgramOptions&, char** values);
};

/// An option without values.
struct FlagOption {
    const char* name;
    void (*apply)(ProgramOptions&);
};

// Only the first "-i" (iterations) can match: "-i DEG" of the usage text
// never sets the inclination, as in the Fortran-era program.
const ValueOption VALUE_OPTIONS[] = {
    {"-o", 1, [](ProgramOptions& o, char** v) { o.output_prefix = v[0]; }},
    {"-i", 1,
     [](ProgramOptions& o, char** v) { o.max_iterations = std::stoi(v[0]); }},
    {"-t", 1,
     [](ProgramOptions& o, char** v) { o.tolerance = std::stod(v[0]); }},
    {"-epoch", 1,
     [](ProgramOptions& o, char** v) {
         o.epoch_mjd = std::stod(v[0]);
         o.have_initial_orbit = true;
     }},
    {"-a", 1,
     [](ProgramOptions& o, char** v) {
         o.a = std::stod(v[0]);
         o.have_initial_orbit = true;
     }},
    {"-e", 1,
     [](ProgramOptions& o, char** v) {
         o.e = std::stod(v[0]);
         o.have_initial_orbit = true;
     }},
    {"-omega", 1,
     [](ProgramOptions& o, char** v) {
         o.omega_deg = std::stod(v[0]);
         o.have_initial_orbit = true;
     }},
    {"-Omega", 1,
     [](ProgramOptions& o, char** v) {
         o.Omega_deg = std::stod(v[0]);
         o.have_initial_orbit = true;
     }},
    {"-M", 1,
     [](ProgramOptions& o, char** v) {
         o.M_deg = std::stod(v[0]);
         o.have_initial_orbit = true;
     }},
    {"--ephem", EPHEMERIS_VALUE_COUNT,
     [](ProgramOptions& o, char** v) {
         o.ephem_start = std::stod(v[0]);
         o.ephem_end = std::stod(v[1]);
         o.ephem_step = std::stod(v[2]);
         o.compute_ephemeris = true;
     }},
    {"--ca", 2,
     [](ProgramOptions& o, char** v) {
         o.ca_start = std::stod(v[0]);
         o.ca_end = std::stod(v[1]);
         o.find_close_approaches = true;
     }},
    {"--moid", 1, [](ProgramOptions& o, char** v) {
         o.moid_planet = std::stoi(v[0]);
         o.compute_moid = true;
     }}};

const FlagOption FLAG_OPTIONS[] = {
    {"-v", [](ProgramOptions& o) { o.verbose = true; }},
    {"-q", [](ProgramOptions& o) { o.verbose = false; }},
    {"--no-ephem", [](ProgramOptions& o) { o.compute_ephemeris = false; }},
    {"--no-ca", [](ProgramOptions& o) { o.find_close_approaches = false; }}};

void print_usage(const char* program_name) {
    std::cout << "\nUSAGE: " << program_name
              << " [options] <observations_file>\n\n";
    std::cout << USAGE_OPTIONS;
    for (const char* example : USAGE_EXAMPLES)
        std::cout << "  " << program_name << example;
    std::cout << "\n";
}

/// Index of the last value used by the option at argv[i] (i itself for a
/// flag or a file name).
int apply_option(int i, int argc, char** argv, ProgramOptions& opts) {
    const std::string arg = argv[i];
    for (const auto& option : VALUE_OPTIONS) {
        if (arg != option.name || i + option.value_count >= argc) continue;
        option.apply(opts, argv + i + 1);
        return i + option.value_count;
    }
    for (const auto& option : FLAG_OPTIONS)
        if (arg == option.name) {
            option.apply(opts);
            return i;
        }
    if (arg[0] != '-') opts.obs_file = arg;
    return i;
}

bool is_help(const std::string& arg) { return arg == "-h" || arg == "--help"; }

/// False on -h/--help or without an observations file.
bool parse_args(int argc, char** argv, ProgramOptions& opts) {
    if (argc < 2) return false;
    for (int i = 1; i < argc; ++i) {
        if (is_help(argv[i])) return false;
        i = apply_option(i, argc, argv, opts);
    }
    return !opts.obs_file.empty();
}

/// Rule, title and rule, with the given text before and after.
void print_section(const char* before, const char* title, const char* after) {
    std::cout << before << RULE << "\n"
              << title << "\n"
              << RULE << "\n"
              << after;
}

AstDynConfig engine_config(const ProgramOptions& opts) {
    AstDynConfig config;
    config.verbose = opts.verbose;
    config.max_iterations = opts.max_iterations;
    config.tolerance = opts.tolerance;
    config.propagator_settings.include_planets = true;
    config.propagator_settings.include_asteroids = true;
    return config;
}

physics::KeplerianStateTyped<core::ECLIPJ2000> initial_orbit_of(
    const ProgramOptions& opts) {
    propagation::KeplerianElements initial;
    initial.epoch = time::EpochTDB::from_mjd(opts.epoch_mjd);
    initial.inclination = opts.i_deg * constants::DEG_TO_RAD;
    initial.longitude_ascending_node = opts.Omega_deg * constants::DEG_TO_RAD;
    initial.argument_perihelion = opts.omega_deg * constants::DEG_TO_RAD;
    initial.mean_anomaly = opts.M_deg * constants::DEG_TO_RAD;
    return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        initial.epoch,
        {opts.a, opts.e, initial.inclination * constants::RAD_TO_DEG,
         initial.longitude_ascending_node * constants::RAD_TO_DEG,
         initial.argument_perihelion * constants::RAD_TO_DEG,
         initial.mean_anomaly * constants::RAD_TO_DEG},
        physics::GravitationalParameter::sun());
}

/// The given orbit, else one from IOD; false when IOD fails.
bool set_initial_orbit(AstDynEngine& engine, const ProgramOptions& opts) {
    print_section("\n", "STEP 2: Initial Orbit", "\n");
    if (opts.have_initial_orbit) {
        engine.set_initial_orbit(initial_orbit_of(opts));
        return true;
    }
    std::cout << "No initial orbit provided - attempting IOD...\n";
    try {
        engine.set_initial_orbit(engine.initial_orbit_determination());
        return true;
    } catch (const std::exception& e) {
        std::cerr << "ERROR: IOD failed: " << e.what() << "\n";
        std::cerr << "Please provide initial orbit via command line "
                     "options\n";
        return false;
    }
}

// Without --ephem: over the time span of the observations.
void write_ephemeris(AstDynEngine& engine, ProgramOptions& opts) {
    print_section("\n", "STEP 4: Ephemeris Generation", "\n");
    if (opts.ephem_start == 0.0) {
        const auto& obs = engine.observations();
        opts.ephem_start = obs.front().time.mjd();
        opts.ephem_end = obs.back().time.mjd();
    }
    auto ephemeris = engine.compute_ephemeris(
        time::EpochTDB::from_mjd(opts.ephem_start),
        time::EpochTDB::from_mjd(opts.ephem_end), opts.ephem_step);
    std::string ephem_file = opts.output_prefix + "_ephemeris.txt";
    std::ofstream file(ephem_file);
    file << "# AstDyn Ephemeris\n";
    file << "# MJD_TDB   X(AU)   Y(AU)   Z(AU)   VX(AU/day)   "
            "VY(AU/day)   VZ(AU/day)\n";
    file << std::fixed << std::setprecision(EPHEMERIS_DIGITS);
    for (const auto& state : ephemeris) {
        file << state.epoch.mjd() << "  " << state.position.x_si() << "  "
             << state.position.y_si() << "  " << state.position.z_si() << "  "
             << state.velocity.x_si() << "  " << state.velocity.y_si() << "  "
             << state.velocity.z_si() << "\n";
    }
    std::cout << "Ephemeris saved to: " << ephem_file << "\n";
}

// Distances in radii use the Earth radius for every body.
void write_approaches(
    const std::vector<close_approach::CloseApproach>& approaches,
    const std::string& ca_file) {
    std::ofstream file(ca_file);
    file << "# Close Approaches\n";
    file << "# Body  MJD_TDB  Distance(AU)  Distance(Radii)  "
            "V_rel(km/s)\n";
    file << std::fixed << std::setprecision(APPROACH_DIGITS);
    for (const auto& ca : approaches) {
        double vel_kms = ca.relative_velocity_mag * KM_PER_AU / SECONDS_PER_DAY;
        double earth_radius_au = EARTH_RADIUS_KM / KM_PER_AU;
        file << static_cast<int>(ca.body) << "  " << ca.time.mjd() << "  "
             << ca.distance << "  " << ca.distance_in_radii(earth_radius_au)
             << "  " << vel_kms << "\n";
    }
    std::cout << "Close approaches saved to: " << ca_file << "\n";
}

// Without --ca: the observed arc extended by its length on both sides.
void find_approaches(AstDynEngine& engine, ProgramOptions& opts) {
    print_section("\n", "STEP 5: Close Approach Analysis", "\n");
    if (opts.ca_start == 0.0) {
        const auto& obs = engine.observations();
        double span = obs.back().time.mjd() - obs.front().time.mjd();
        opts.ca_start = obs.front().time.mjd() - span;
        opts.ca_end = obs.back().time.mjd() + span;
    }
    auto approaches =
        engine.find_close_approaches(time::EpochTDB::from_mjd(opts.ca_start),
                                     time::EpochTDB::from_mjd(opts.ca_end));
    if (!approaches.empty())
        write_approaches(approaches,
                         opts.output_prefix + "_close_approaches.txt");
}

void print_moid(AstDynEngine& engine, int moid_planet) {
    print_section("\n", "STEP 6: MOID Computation", "\n");
    auto planet = static_cast<ephemeris::CelestialBody>(moid_planet);
    double moid = engine.compute_moid(planet);
    std::cout << "MOID = " << std::fixed << std::setprecision(APPROACH_DIGITS)
              << moid << " AU\n";
}

void print_summary(const OrbitDeterminationResult& result,
                   const std::string& orbit_file) {
    print_section("\n", "SUMMARY", "\n");
    std::cout << "✓ Observations processed: " << result.num_observations
              << "\n";
    std::cout << "✓ Outliers rejected: " << result.num_rejected << "\n";
    std::cout << "✓ RMS residuals: " << std::fixed
              << std::setprecision(RMS_DIGITS) << result.rms_ra << " × "
              << result.rms_dec << " arcsec\n";
    std::cout << "✓ Iterations: " << result.num_iterations << "\n";
    std::cout << "✓ Converged: " << (result.converged ? "Yes" : "No") << "\n";
    std::cout << "✓ Orbit saved: " << orbit_file << "\n";
    print_section("\n", "AstDyn completed successfully!", "\n");
}

/// Fit, optional products and summary; the exit code.
int determine_orbit(ProgramOptions& opts) {
    AstDynEngine engine(engine_config(opts));
    print_section("", "STEP 1: Loading Observations", "\n");
    if (engine.load_observations(opts.obs_file) == 0) {
        std::cerr << "ERROR: No observations loaded\n";
        return 1;
    }
    if (!set_initial_orbit(engine, opts)) return 1;
    print_section("\n", "STEP 3: Orbit Determination", "");
    auto result = engine.fit_orbit();
    std::string orbit_file = opts.output_prefix + ".oef";
    engine.export_orbit(orbit_file, "oef");
    if (opts.compute_ephemeris) write_ephemeris(engine, opts);
    if (opts.find_close_approaches) find_approaches(engine, opts);
    if (opts.compute_moid) print_moid(engine, opts.moid_planet);
    print_summary(result, orbit_file);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    std::cout << BANNER;
    ProgramOptions opts;
    if (!parse_args(argc, argv, opts)) {
        print_usage(argv[0]);
        return 1;
    }
    try {
        return determine_orbit(opts);
    } catch (const std::exception& e) {
        std::cerr << "\nERROR: " << e.what() << "\n\n";
        return 1;
    }
}

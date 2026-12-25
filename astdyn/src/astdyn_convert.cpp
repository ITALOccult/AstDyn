/**
 * @file astdyn_convert.cpp
 * @brief Tool to convert Fortran orbit fitting configuration to C++ format
 *
 * Usage:
 *   astdyn_convert --input path/to/object.oef [options]
 *
 * Converts:
 * - MEAN elements → OSCULATING elements
 * - .rwo files → validated observations
 * - .opt files → modern configuration
 */

#include <astdyn/io/AstDynConfig.hpp>
#include <astdyn/AstDynEngine.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

#include "astdyn_convert_constants.hpp"
#include "astdyn/core/MemberPointer.hpp"

using namespace astdyn;
using namespace astdyn::config;

namespace convert_cli {

/// Options of the command line.
struct ProgramOptions {
    std::string config_dir;
    std::string object_name;
    std::string oef_file;
    std::string obs_file;
    std::string output_dir = ".";
    bool convert_mean = false;
    bool verbose = false;
};

/// An option followed by its value.
struct ValueOption {
    const char* name;
    MemberPointer<ProgramOptions, std::string> field;
};

/// An option that switches something on.
struct FlagOption {
    const char* name;
    MemberPointer<ProgramOptions, bool> field;
};

const ValueOption VALUE_OPTIONS[] = {
    {"--config", &ProgramOptions::config_dir},
    {"--object", &ProgramOptions::object_name},
    {"--oef", &ProgramOptions::oef_file},
    {"--obs", &ProgramOptions::obs_file},
    {"--output", &ProgramOptions::output_dir}};

const FlagOption FLAG_OPTIONS[] = {
    {"--convert-mean", &ProgramOptions::convert_mean},
    {"--verbose", &ProgramOptions::verbose},
    {"-v", &ProgramOptions::verbose}};

/// Prints the help text.
void print_usage() { std::cout << astdyn_convert::USAGE_TEXT << "\n"; }

bool is_help(const std::string& arg) { return arg == "--help" || arg == "-h"; }

/// Stores value when arg names a value option; true when it does.
bool set_value(ProgramOptions& opts, const std::string& arg,
               const char* value) {
    for (const auto& option : VALUE_OPTIONS) {
        if (arg != option.name) continue;
        opts.*option.field = value;
        return true;
    }
    return false;
}

/// Switches on the flag that arg names; unknown arguments are ignored.
void set_flag(ProgramOptions& opts, const std::string& arg) {
    for (const auto& option : FLAG_OPTIONS)
        if (arg == option.name) opts.*option.field = true;
}

/// Options from the command line; --help prints the usage and exits.
ProgramOptions parse_args(int argc, char** argv) {
    ProgramOptions opts;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (is_help(arg)) {
            print_usage();
            exit(0);
        }
        if (i + 1 < argc && set_value(opts, arg, argv[i + 1])) {
            ++i;
            continue;
        }
        set_flag(opts, arg);
    }
    return opts;
}

}  // namespace convert_cli

namespace convert_report {

using propagation::KeplerianElements;

/// Prints the elements under a title.
void print_elements(const KeplerianElements& elem, const std::string& label) {
    std::cout << "\n=== " << label << " ===\n";
    std::cout << std::fixed << std::setprecision(astdyn_convert::SHAPE_DIGITS);
    std::cout << "Epoch:  " << elem.epoch.mjd() << " MJD TDB\n";
    std::cout << "a:      " << elem.semi_major_axis << " AU\n";
    std::cout << "e:      " << elem.eccentricity << "\n";
    std::cout << std::setprecision(astdyn_convert::ANGLE_DIGITS);
    std::cout << "i:      " << (elem.inclination * constants::RAD_TO_DEG)
              << " deg\n";
    std::cout << "Ω:      "
              << (elem.longitude_ascending_node * constants::RAD_TO_DEG)
              << " deg\n";
    std::cout << "ω:      "
              << (elem.argument_perihelion * constants::RAD_TO_DEG) << " deg\n";
    std::cout << "M:      " << (elem.mean_anomaly * constants::RAD_TO_DEG)
              << " deg\n";
}

double difference_deg(double osculating_rad, double mean_rad) {
    return (osculating_rad - mean_rad) * constants::RAD_TO_DEG;
}

void print_shape_differences(const KeplerianElements& mean_elem,
                             const KeplerianElements& osc_elem) {
    std::cout << std::scientific
              << std::setprecision(astdyn_convert::SHAPE_DIFFERENCE_DIGITS);
    std::cout << "Δa:     "
              << (osc_elem.semi_major_axis - mean_elem.semi_major_axis)
              << " AU\n";
    std::cout << "Δe:     " << (osc_elem.eccentricity - mean_elem.eccentricity)
              << "\n";
}

void print_angle_differences(const KeplerianElements& mean_elem,
                             const KeplerianElements& osc_elem) {
    std::cout << std::fixed
              << std::setprecision(astdyn_convert::ANGLE_DIFFERENCE_DIGITS);
    std::cout << "Δi:     "
              << difference_deg(osc_elem.inclination, mean_elem.inclination)
              << " deg\n";
    std::cout << "ΔΩ:     "
              << difference_deg(osc_elem.longitude_ascending_node,
                                mean_elem.longitude_ascending_node)
              << " deg\n";
    std::cout << "Δω:     "
              << difference_deg(osc_elem.argument_perihelion,
                                mean_elem.argument_perihelion)
              << " deg\n";
    std::cout << "ΔM:     "
              << difference_deg(osc_elem.mean_anomaly, mean_elem.mean_anomaly)
              << " deg\n";
}

/// Prints OSCULATING - MEAN for every element.
void compare_elements(const KeplerianElements& mean_elem,
                      const KeplerianElements& osc_elem) {
    std::cout << "\n=== Differences (OSCULATING - MEAN) ===\n";
    print_shape_differences(mean_elem, osc_elem);
    print_angle_differences(mean_elem, osc_elem);
}

/// True when the conversion changed a or e.
bool has_changed(const KeplerianElements& original,
                 const KeplerianElements& converted) {
    const double tolerance = astdyn_convert::UNCHANGED_ELEMENT_TOLERANCE;
    return std::abs(original.semi_major_axis - converted.semi_major_axis) >
               tolerance ||
           std::abs(original.eccentricity - converted.eccentricity) >
               tolerance;
}

const char* element_type_label(OrbitalElementSubType type) {
    return type == OrbitalElementSubType::MEAN ? "MEAN" : "OSCULATING";
}

}  // namespace convert_report

namespace {

using convert_cli::ProgramOptions;

/// Writes the osculating version of oef_data to <output_dir>/<name>_osc.oef.
void save_osculating(const OrbitalElementFile& oef_data,
                     const std::string& output_dir) {
    auto osc_elem = OEFFileHandler::meanToOsculating(oef_data.keplerian);
    convert_report::print_elements(osc_elem, "Osculating Elements");
    convert_report::compare_elements(oef_data.keplerian, osc_elem);
    OrbitalElementFile oef_osc = oef_data;
    oef_osc.keplerian = osc_elem;
    oef_osc.element_type = OrbitalElementSubType::OSCULATING;
    std::string output_file =
        output_dir + "/" + oef_data.object_name + "_osc.oef";
    OEFFileHandler::write(output_file, oef_osc);
    std::cout << "\nConverted elements saved to: " << output_file << "\n";
}

int convert_oef(const ProgramOptions& opts) {
    std::cout << "Loading OEF file: " << opts.oef_file << "\n\n";
    auto oef_data = OEFFileHandler::read(opts.oef_file);
    std::cout << "Object: " << oef_data.object_name << "\n";
    std::cout << "Format: " << oef_data.element_format << "\n";
    std::cout << "Type:   "
              << convert_report::element_type_label(oef_data.element_type)
              << "\n";
    convert_report::print_elements(oef_data.keplerian, "Original Elements");
    if (oef_data.element_type == OrbitalElementSubType::MEAN ||
        opts.convert_mean)
        save_osculating(oef_data, opts.output_dir);
    return 0;
}

void report_elements(const AstDynConfigManager& config_mgr) {
    auto elements = config_mgr.getOsculatingElements();
    auto original = config_mgr.getOriginalElements();
    convert_report::print_elements(original, "Original Elements");
    if (!convert_report::has_changed(original, elements)) return;
    convert_report::print_elements(elements, "Converted to Osculating");
    convert_report::compare_elements(original, elements);
}

void report_observations(const AstDynConfigManager& config_mgr) {
    auto observations = config_mgr.getValidObservations();
    std::cout << "\nObservations: " << observations.size() << " loaded\n";
    if (observations.empty()) return;
    std::cout << "Time span: " << observations.front().time.mjd() << " - "
              << observations.back().time.mjd() << " MJD\n";
}

int convert_configuration(const ProgramOptions& opts) {
    AstDynConfigManager config_mgr;
    std::cout << "Loading configuration from: " << opts.config_dir << "\n";
    std::cout << "Object name: " << opts.object_name << "\n\n";
    if (!config_mgr.loadConfiguration(opts.config_dir, opts.object_name)) {
        std::cerr << "Error: Failed to load configuration\n";
        return 1;
    }
    report_elements(config_mgr);
    report_observations(config_mgr);
    if (!opts.output_dir.empty()) {
        config_mgr.saveConfiguration(opts.output_dir, opts.object_name);
        std::cout << "\nConfiguration saved to: " << opts.output_dir << "\n";
    }
    std::cout << "\nConversion complete!\n";
    return 0;
}

/// Exit code of the conversion the options ask for.
int convert(const ProgramOptions& opts) {
    if (!opts.config_dir.empty()) return convert_configuration(opts);
    if (!opts.oef_file.empty()) return convert_oef(opts);
    std::cerr << "Error: Must specify --config or --oef\n";
    convert_cli::print_usage();
    return 1;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        convert_cli::print_usage();
        return 1;
    }
    auto opts = convert_cli::parse_args(argc, argv);
    std::cout << "AstDyn Configuration Converter\n";
    std::cout << "==============================\n\n";
    try {
        return convert(opts);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}

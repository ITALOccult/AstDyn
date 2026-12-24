#pragma once
/// The pieces of ioccultcalc: options, bodies to load, outputs to write.

#include <boost/program_options.hpp>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "astdyn/AstDyn.hpp"
#include "astdyn/core/IOCConfig.hpp"
#include "astdyn/pipeline/OrbitPublication.hpp"
#include "astdyn/pipeline/Pipeline.hpp"
#include "astdyn/pipeline/ShapeBands.hpp"
#include "astdyn/star/StarOptions.hpp"

namespace ioccultcalc {

namespace po = boost::program_options;
using namespace astdyn;
using namespace astdyn::pipeline;

/// The parsed command line and the configuration file it names.
struct CommandLine {
    po::variables_map vm;
    core::IOCConfig config;
};

/// A setting given both as an option and as a configuration key.
struct OptionKey {
    std::string option;
    std::string key;
};

/// The command-line option when given, else the configuration key, else
/// @p fallback.
template <typename T>
T option_or_config(const CommandLine& cli, const OptionKey& names,
                   const T& fallback) {
    const auto& vm = cli.vm;
    if (vm.count(names.option) && !vm[names.option].defaulted())
        return vm[names.option].as<T>();
    return cli.config.get<T>(names.key, fallback);
}

/// The option when given, else the configuration key, else "".
std::string option_or_key(const CommandLine& cli, const OptionKey& names);

/// What to search: asteroids, SPK bodies and the start of the window.
struct Targets {
    std::vector<std::string> asteroid_ids;
    double start_jd = 0.0;
    std::string system_kernel;
    std::string system_ids;
};

/// Everything a phase of the prediction reads or fills.
struct Prediction {
    const CommandLine& cli;
    const Targets& targets;
    const StarSelection& stars;
    Session& session;
    BodySet& bodies;
};

/// Where the outputs go and what they are called.
struct OutputFiles {
    std::string directory;
    std::string prefix;
    std::string xml;
    std::string json;
    std::string svg;
    std::string kml;
    bool should_write_empty = false;

    [[nodiscard]] std::string in_directory(const std::string& name) const;
};

// --- ioccultcalc_options.cpp ---
po::options_description cli_options();

// --- ioccultcalc_requests.cpp ---
Targets requested_targets(const CommandLine& cli);
double requested_duration_days(const CommandLine& cli, double start_jd);
SessionOptions session_options(const po::variables_map& vm);

/// --fit-profile and the options of the single fit choices.
void add_fit_options(po::options_description& desc);
/// The fit choices of @p config with the command-line options added where
/// @p file_config does not set the key (fit.profile first, then the single
/// keys over it); nullopt when no fit option was given.
std::optional<FitOptions> requested_fit_options(
    const po::variables_map& vm, const core::IOCConfig& file_config,
    const AstDynConfig& config);
SearchSettings requested_search_settings(const CommandLine& cli,
                                         const SearchSettings& defaults,
                                         double mag_limit);
OutputFiles requested_outputs(const CommandLine& cli);

// --- ioccultcalc_mpc.cpp ---
/// Whether the command line asks for MPC downloads instead of a prediction.
bool has_mpc_request(const CommandLine& cli);

/// --analyze-star given: the star analysis replaces the search.
[[nodiscard]] bool has_star_analysis_request(const CommandLine& cli);

/// EXIT_FIT_FAILED when a requested fit failed for some asteroid (the
/// prediction used the given orbit), else 0; the count goes to stderr.
[[nodiscard]] int fit_failure_exit_code(const BodySet& bodies);

// --- ioccultcalc_publish.cpp ---
/// --publish-orbits given: the orbits are fitted and written, no search.
[[nodiscard]] bool has_publication_request(const CommandLine& cli);

/// Fits and writes the orbits of --publish-orbits; EXIT_FIT_FAILED when a
/// fit failed (nothing is written for that asteroid).
int publication_exit_code(const CommandLine& cli, Session& session);

/// The keys star.* of --conf; the deflection follows --fit-profile when the
/// file names neither the profile nor the deflection.
[[nodiscard]] star::StarAnalysisOptions requested_star_options(
    const CommandLine& cli);

/// Analyses the stars of --analyze-star at --epoch (star::analyze), prints
/// them and writes --json-output and --xml-output.
int star_analysis_exit_code(const CommandLine& cli, Session& session);
/// Runs them. @return the exit code of the program.
/// @throws io::OfflineModeError in off-line mode.
int mpc_download_exit_code(const CommandLine& cli);

// --- ioccultcalc_bodies.cpp ---
/// The rows of --asteroid-info by asteroid number.
using AsteroidInfoTable = std::map<std::string, io::AsteroidInfo>;

/// The table of --asteroid-info; empty when not given.
AsteroidInfoTable requested_asteroid_info(const CommandLine& cli);

/// @p config for the fit of @p id with its diameter of --asteroid-info; not
/// given there, the fit takes the measured one of allnum.db.
AstDynConfig with_given_diameter(AstDynConfig config,
                                 const AsteroidInfoTable& info,
                                 const std::string& id);

/// Phases 3-5: asteroids, SPK bodies and configured satellites.
void load_bodies(const Prediction& prediction);

// --- ioccultcalc_system.cpp ---
/// Bodies of --bsp / --system-ids and satellites of system_bodies.<id>.
void add_system_bodies(const Prediction& prediction);

// --- ioccultcalc_uncertainty.cpp ---
/// Phase 7: track uncertainty from --covariance or from the .eq1.
void apply_requested_uncertainty(const Prediction& prediction,
                                 std::vector<Candidate>& candidates);

// --- ioccultcalc_shapes.cpp ---
/// --shape-models and --shape-cache.
void add_shape_options(po::options_description& desc);

/// The DAMIT models, or nothing when --shape-models is not given.
class RequestedShapes {
public:
    explicit RequestedShapes(const CommandLine& cli);

    /// The bands of @p candidate; nullopt when shapes were not asked for.
    /// Says on the console what each model gives, or why there is none.
    [[nodiscard]] std::optional<ShapeBands> bands_of(const Candidate& candidate,
                                                     double diameter_km);

private:
    std::optional<shape::DamitArchive> archive_;
    std::map<std::string, shape::AsteroidShapes> by_asteroid_;
};

/// The map entries of an event, the primary bands first: @p circle alone
/// without shapes; the calibrated silhouettes, the circle, then the
/// indicative silhouettes with them.
std::vector<MapEntry> entries_with_shapes(
    const MapEntry& circle, const std::optional<ShapeBands>& bands);

// --- ioccultcalc_outputs.cpp ---
/// Phases 9-10: shadow paths, event files and maps.
void export_events(const Prediction& prediction,
                   const std::vector<Candidate>& candidates,
                   const OutputFiles& outputs);

}  // namespace ioccultcalc

#include <filesystem>

#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// "*" means 1..objects.all_max (default 1000): a whole-catalogue campaign
/// must be asked for.
std::string expand_all_asteroids(const std::string& specification,
                                 const core::IOCConfig& config) {
    if (specification != "*") return specification;
    return "1-" + std::to_string(config.get<int>("objects.all_max",
                                                 DEFAULT_ALL_ASTEROIDS_MAX));
}

/// objects.asteroids (configuration) first, then --asteroid, then the flat
/// key 'asteroid'.
std::vector<std::string> requested_asteroids(const CommandLine& cli) {
    const auto& config = cli.config;
    std::string specification;
    if (config.has("objects.asteroids"))
        specification = config.get<std::string>("objects.asteroids", "");
    else if (cli.vm.count("asteroid"))
        specification = cli.vm["asteroid"].as<std::string>();
    else if (config.has("asteroid"))
        specification = config.get<std::string>("asteroid", "");
    return parse_asteroid_list(expand_all_asteroids(specification, config));
}

/// time.start first, then --jd-start, then the flat key 'jd-start'; 0 when
/// none.
double requested_start_jd(const CommandLine& cli) {
    if (cli.config.has("time.start"))
        return parse_epoch_to_jd(cli.config.get<std::string>("time.start", ""));
    if (cli.vm.count("jd-start")) return cli.vm["jd-start"].as<double>();
    return cli.config.get<double>("jd-start", 0.0);
}

void read_filter_keys(const core::IOCConfig& config, SearchSettings& settings) {
    const auto from_config = [&](const char* key, double& field) {
        if (config.has(key)) field = config.get<double>(key, field);
    };
    from_config("filters.diameter_min_km", settings.min_asteroid_diameter_km);
    from_config("filters.diameter_max_km", settings.max_asteroid_diameter_km);
    from_config("filters.star_mag_max", settings.max_mag_star);
    from_config("filters.event_duration_s_min", settings.min_duration_s);
    from_config("filters.drop_mag_min", settings.min_mag_drop);
    from_config("filters.max_gaia_ruwe", settings.max_gaia_ruwe);
}

void read_filter_options(const po::variables_map& vm,
                         SearchSettings& settings) {
    const auto from_option = [&](const char* option, double& field) {
        if (vm.count(option)) field = vm[option].as<double>();
    };
    from_option("min-duration", settings.min_duration_s);
    from_option("min-diameter", settings.min_asteroid_diameter_km);
    from_option("lat", settings.obs_lat);
    from_option("lon", settings.obs_lon);
    from_option("max-dist-km", settings.max_obs_dist_km);
    from_option("max-ruwe", settings.max_gaia_ruwe);
    from_option("max-moon-phase", settings.max_moon_phase);
    from_option("min-moon-dist", settings.min_moon_dist);
    if (vm.count("max-shadow-dist"))
        settings.max_shadow_distance =
            physics::Distance::from_km(vm["max-shadow-dist"].as<double>());
}

}  // namespace

std::string option_or_key(const CommandLine& cli, const OptionKey& names) {
    return cli.vm.count(names.option)
               ? cli.vm[names.option].as<std::string>()
               : cli.config.get<std::string>(names.key, "");
}

std::string OutputFiles::in_directory(const std::string& name) const {
    return (std::filesystem::path(directory) / name).string();
}

Targets requested_targets(const CommandLine& cli) {
    Targets targets;
    targets.asteroid_ids = requested_asteroids(cli);
    targets.start_jd = requested_start_jd(cli);
    targets.system_kernel = option_or_key(cli, {"bsp", "bsp"});
    targets.system_ids = option_or_key(cli, {"system-ids", "system-ids"});
    return targets;
}

/// time.end, then time.duration_days, then --duration, then the flat key
/// 'duration'.
double requested_duration_days(const CommandLine& cli, double start_jd) {
    const auto& config = cli.config;
    if (config.has("time.end"))
        return parse_epoch_to_jd(config.get<std::string>("time.end", "")) -
               start_jd;
    if (config.has("time.duration_days"))
        return config.get<double>("time.duration_days", DEFAULT_DURATION_DAYS);
    return option_or_config<double>(cli, {"duration", "duration"},
                                    DEFAULT_DURATION_DAYS);
}

SessionOptions session_options(const po::variables_map& vm) {
    SessionOptions options;
    if (vm.count("conf")) options.config_file = vm["conf"].as<std::string>();
    if (vm.count("ephemeris"))
        options.planetary_ephemeris_file = vm["ephemeris"].as<std::string>();
    if (vm.count("asteroid-ephemeris"))
        options.asteroid_ephemeris_file =
            vm["asteroid-ephemeris"].as<std::string>();
    options.preferred_catalog = vm["catalog"].as<std::string>();
    options.is_offline = vm["off-line-mode"].as<bool>();
    return options;
}

/// The filters block of the configuration, then the command-line filters
/// over it.
SearchSettings requested_search_settings(const CommandLine& cli,
                                         const SearchSettings& defaults,
                                         double mag_limit) {
    SearchSettings settings = defaults;
    settings.max_mag_star = mag_limit;
    read_filter_keys(cli.config, settings);
    read_filter_options(cli.vm, settings);
    return settings;
}

OutputFiles requested_outputs(const CommandLine& cli) {
    OutputFiles files;
    files.directory = option_or_key(cli, {"out-dir", "out-dir"});
    files.prefix =
        option_or_config<std::string>(cli, {"prefix", "prefix"}, "occ");
    files.xml = option_or_key(cli, {"xml-output", "xml-output"});
    files.json = option_or_key(cli, {"json-output", "json-output"});
    files.svg = option_or_key(cli, {"svg-output", "svg-output"});
    files.kml = cli.vm.count("kml") ? cli.vm["kml"].as<std::string>() : "";
    files.should_write_empty =
        cli.config.get<bool>("output.write_empty", false);
    if (!files.directory.empty())
        std::filesystem::create_directories(files.directory);
    return files;
}

}  // namespace ioccultcalc

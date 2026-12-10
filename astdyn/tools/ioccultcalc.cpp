// ioccultcalc: command-line front end of the occultation pipeline.
//
// Every computing step is a call to astdyn::pipeline
// (include/astdyn/pipeline/); this file only turns options and configuration
// keys into those calls. docs/API_PIPELINE.md describes the phases for programs
// that call them directly.

#include "astdyn/AstDyn.hpp"
#include "astdyn/core/IOCConfig.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/pipeline/Pipeline.hpp"

#include <boost/program_options.hpp>

#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>

using namespace astdyn;
using namespace astdyn::pipeline;
namespace po = boost::program_options;

namespace {

po::options_description cli_options() {
    po::options_description desc(
        "ioccultcalc: AstDyn Occultation Tool CLI\nUsage: ioccultcalc "
        "--asteroid <num1,num2,start-end...> --jd-start <jd> --duration "
        "<days>");
    desc.add_options()("help,h", "produce help message")(
        "conf", po::value<std::string>(),
        "JSON configuration file for AstDynEngine")(
        "asteroid", po::value<std::string>(),
        "asteroid designations (comma-separated, ranges like '1-100', or "
        "'@file')")("jd-start", po::value<double>(),
                    "start Julian Date for searching (TDB)")(
        "duration", po::value<double>()->default_value(1.0),
        "search duration in days")(
        "mag", po::value<double>()->default_value(15.0),
        "magnitude limit for stars")("xml-output", po::value<std::string>(),
                                     "save found occultations to XML")(
        "json-output", po::value<std::string>(),
        "save found occultations to native JSON")(
        "svg-output", po::value<std::string>(),
        "save world map with paths to SVG")(
        "only-observable", po::bool_switch()->default_value(false),
        "keep only events with a point of the central line where the Sun is "
        "below -12 deg and the star above 10 deg")(
        "kml", po::value<std::string>(),
        "save the shadow paths of all matches to KML (Google Earth)")(
        "out-dir", po::value<std::string>(),
        "base directory for all output files")(
        "prefix", po::value<std::string>()->default_value("occ"),
        "prefix for individual output files")(
        "lat", po::value<double>(),
        "observer latitude (degrees) for regional search")(
        "lon", po::value<double>(),
        "observer longitude (degrees) for regional search")(
        "alt", po::value<double>()->default_value(0.0),
        "observer altitude (meters)")(
        "max-dist-km", po::value<double>(),
        "maximum distance from observer to shadow centerline [km]")(
        "min-duration", po::value<double>(),
        "minimum event duration [seconds]")("min-diameter", po::value<double>(),
                                            "minimum asteroid diameter [km]")(
        "bsp", po::value<std::string>(),
        "path to satellite ephemeris file (BSP)")(
        "system-ids", po::value<std::string>(),
        "comma-separated NAIF IDs for system bodies (e.g. 100,201)")(
        "covariance,c", po::value<std::string>(),
        "path to orbital covariance file (.cor or .csv)")(
        "clones,n", po::value<int>()->default_value(0),
        "number of Monte Carlo clones to generate")(
        "zoom", po::value<double>()->default_value(1.0),
        "zoom level for SVG map")("map-lat", po::value<double>(),
                                  "center latitude for SVG map")(
        "map-lon", po::value<double>(), "center longitude for SVG map")(
        "max-ruwe", po::value<double>(), "maximum Gaia DR3 RUWE for stars")(
        "max-moon-phase", po::value<double>(),
        "maximum Moon phase [0.0 - 1.0]")(
        "min-moon-dist", po::value<double>(),
        "minimum angular distance from Moon [degrees]")(
        "max-shadow-dist", po::value<double>(),
        "maximum shadow search distance [km]")(
        "catalog", po::value<std::string>()->default_value("gaia_dr3"),
        "stellar catalog to use (gaia_dr3, legacy)")(
        "multibody", po::bool_switch()->default_value(false),
        "use high-precision multibody propagator for refinement")(
        "star-offset-mas", po::value<double>()->default_value(0.0),
        "apply RA offset to star in mas (e.g. for duplicity correction)")(
        "star", po::value<std::string>(),
        "Gaia source_id to keep, or a local CSV file of stars "
        "(gaia_source column names) searched instead of the catalogue")(
        "asteroid-info", po::value<std::string>(),
        "local CSV with name, diameter and diameter_error "
        "per asteroid number (km)")(
        "eq1", po::value<std::string>(),
        "local AstDyS .eq1 orbit for the single --asteroid")(
        "elements-dir", po::value<std::string>(),
        "directory of <number>.eq1 orbits (same as objects.elements_dir)")(
        "ephemeris", po::value<std::string>(),
        "planetary ephemeris (JPL DE .bsp)")(
        "asteroid-ephemeris", po::value<std::string>(),
        "SPK of the perturbing asteroids (e.g. sb441-n16.bsp)")(
        "off-line-mode", po::bool_switch()->default_value(false),
        "never go online: any access to Horizons, the Gaia archive, AstDyS or "
        "MPC "
        "is an error, and so is a missing or unreadable .eq1");

    return desc;
}

/// The command-line option when given, else the configuration key, else @p
/// fallback.
template <typename T>
T option_or_config(const po::variables_map& vm, const core::IOCConfig& config,
                   const std::string& option, const std::string& key,
                   const T& fallback) {
    if (vm.count(option) && !vm[option].defaulted()) return vm[option].as<T>();
    return config.get<T>(key, fallback);
}

/// "*" means 1..objects.all_max (default 1000): a whole-catalogue campaign must
/// be asked for.
std::string expand_all_asteroids(const std::string& specification,
                                 const core::IOCConfig& config) {
    if (specification != "*") return specification;
    return "1-" + std::to_string(config.get<int>("objects.all_max", 1000));
}

/// objects.asteroids (configuration) first, then --asteroid, then the flat key
/// 'asteroid'.
std::vector<std::string> requested_asteroids(const po::variables_map& vm,
                                             const core::IOCConfig& config) {
    std::string specification;
    if (config.has("objects.asteroids"))
        specification = config.get<std::string>("objects.asteroids", "");
    else if (vm.count("asteroid"))
        specification = vm["asteroid"].as<std::string>();
    else if (config.has("asteroid"))
        specification = config.get<std::string>("asteroid", "");
    return parse_asteroid_list(expand_all_asteroids(specification, config));
}

/// time.start first, then --jd-start, then the flat key 'jd-start'; 0 when
/// none.
double requested_start_jd(const po::variables_map& vm,
                          const core::IOCConfig& config) {
    if (config.has("time.start"))
        return parse_epoch_to_jd(config.get<std::string>("time.start", ""));
    if (vm.count("jd-start")) return vm["jd-start"].as<double>();
    return config.get<double>("jd-start", 0.0);
}

/// time.end, then time.duration_days, then --duration, then the flat key
/// 'duration'.
double requested_duration_days(const po::variables_map& vm,
                               const core::IOCConfig& config, double start_jd) {
    if (config.has("time.end"))
        return parse_epoch_to_jd(config.get<std::string>("time.end", "")) -
               start_jd;
    if (config.has("time.duration_days"))
        return config.get<double>("time.duration_days", 1.0);
    return option_or_config<double>(vm, config, "duration", "duration", 1.0);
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

OrbitFiles requested_orbit_files(const po::variables_map& vm,
                                 const core::IOCConfig& config,
                                 std::size_t asteroid_count, bool is_offline) {
    OrbitFiles files;
    files.is_offline = is_offline;
    files.elements_dir =
        vm.count("elements-dir")
            ? vm["elements-dir"].as<std::string>()
            : config.get<std::string>("objects.elements_dir", "");
    if (!vm.count("eq1")) return files;
    if (asteroid_count != 1)
        throw std::runtime_error("--eq1 needs exactly one --asteroid");
    files.single_eq1 = vm["eq1"].as<std::string>();
    return files;
}

/// Everything needed to turn an asteroid number into a body of the set.
struct AsteroidSources {
    OrbitFiles orbit_files;
    std::map<std::string, io::AsteroidInfo> info;
    std::string observations_dir;  ///< empty: no orbit fit
    io::HorizonsClient horizons;
    bool is_offline = false;
};

AsteroidSources requested_asteroid_sources(const po::variables_map& vm,
                                           const core::IOCConfig& config,
                                           std::size_t asteroid_count,
                                           bool is_offline) {
    AsteroidSources sources;
    sources.orbit_files =
        requested_orbit_files(vm, config, asteroid_count, is_offline);
    sources.is_offline = is_offline;
    if (vm.count("asteroid-info")) {
        const std::string path = vm["asteroid-info"].as<std::string>();
        sources.info = read_asteroid_info(path);
        std::cout << "[ioccultcalc] dati fisici di " << sources.info.size()
                  << " asteroidi da " << path << "\n";
    }
    const std::string observations_dir = io::expand_home(
        config.get<std::string>("objects.observations_dir", ""));
    const bool is_fit_enabled = config.get<bool>("diffcorr.enabled", false);
    if (is_fit_enabled && observations_dir.empty())
        std::cout << "[fit] ATTENZIONE: diffcorr.enabled=true ma "
                     "objects.observations_dir "
                     "non e' impostata: nessun fit verra' eseguito.\n";
    if (is_fit_enabled) sources.observations_dir = observations_dir;
    return sources;
}

/// Phases 3-5 for one asteroid. @throws on any failure; the caller decides
/// whether to skip.
bool add_one_asteroid(const std::string& id, AsteroidSources& sources,
                      BodySet& bodies, const AstDynConfig& engine_config) {
    auto orbit = load_orbit(id, sources.orbit_files, bodies.window().start,
                            sources.horizons);
    if (!orbit) {
        std::cerr << "[ioccultcalc] ERRORE: JPL Horizons non ha restituito "
                     "elementi per '"
                  << id << "'. L'asteroide sara' ignorato.\n";
        return false;
    }
    if (!sources.observations_dir.empty()) {
        if (auto refined = refine_orbit(
                *orbit, sources.observations_dir + "/" + id + ".rwo",
                engine_config))
            orbit = std::move(refined);
    }
    const auto info = sources.info.find(id);
    const PhysicsSources physics_sources{
        info == sources.info.end() ? nullptr : &info->second, orbit->h_and_g,
        sources.is_offline};
    bodies.add_asteroid(
        id, *orbit,
        resolve_asteroid_physics(id, physics_sources, sources.horizons));
    return true;
}

/// A failing asteroid is skipped, so one bad orbit does not stop a long batch,
/// except in off-line mode, where an incomplete data set is an error.
void add_asteroids(const std::vector<std::string>& ids,
                   AsteroidSources& sources, BodySet& bodies,
                   const AstDynConfig& engine_config) {
    if (ids.empty()) return;
    std::cout << "[ioccultcalc] Pre-calcolo polinomi per " << ids.size()
              << " corpi\n";
    std::size_t skipped_count = 0;
    for (const auto& id : ids) {
        try {
            add_one_asteroid(id, sources, bodies, engine_config);
        } catch (const std::exception& e) {
            if (sources.is_offline) throw;
            std::cerr << "[ioccultcalc] SKIP '" << id << "': " << e.what()
                      << "\n";
            ++skipped_count;
        }
    }
    if (skipped_count > 0)
        std::cout << "[ioccultcalc] " << skipped_count
                  << " asteroidi saltati (vedi SKIP sopra).\n";
}

constexpr double kPlaceholderSatelliteDiameterKm = 10.0;
constexpr double kPlaceholderSatelliteHMag = 15.0;
constexpr double kUnsetHMag = 999.0;

/// Physical data from system_bodies.<id>; placeholders (10 km, H=15) with a
/// warning.
AsteroidPhysics configured_body_physics(const core::IOCConfig& config,
                                        const std::string& id) {
    const std::string key = "system_bodies." + id;
    AsteroidPhysics physics{config.get<std::string>(key + ".name", ""),
                            config.get<double>(key + ".diameter_km", 0.0), 0.0,
                            config.get<double>(key + ".H", kUnsetHMag), 0.15};
    if (physics.diameter_km <= 0.0) {
        physics.diameter_km = kPlaceholderSatelliteDiameterKm;
        std::cout << "[sistema] " << id << ": diametro non specificato, uso "
                  << kPlaceholderSatelliteDiameterKm
                  << " km (SEGNAPOSTO). La larghezza dell'ombra e la durata "
                     "dell'evento saranno inattendibili: "
                  << "indicare il valore reale in " << key << ".diameter_km\n";
    }
    if (physics.h_mag > kUnsetHMag - 1.0) {
        physics.h_mag = kPlaceholderSatelliteHMag;
        std::cout << "[sistema] " << id
                  << ": magnitudine assoluta non specificata, uso H="
                  << kPlaceholderSatelliteHMag
                  << " (segnaposto): il calo di luce sara' indicativo\n";
    }
    return physics;
}

/// Bodies of --bsp / bsp listed by NAIF code in --system-ids / system-ids.
void add_spk_bodies(const std::string& kernel_file,
                    const std::vector<std::string>& naif_ids,
                    const core::IOCConfig& config, BodySet& bodies) {
    if (kernel_file.empty() || naif_ids.empty()) return;
    std::cout << "[ioccultcalc] Aggiunta di " << naif_ids.size()
              << " corpi da BSP: " << kernel_file << "\n";
    auto kernel = std::make_shared<io::SPKReader>(kernel_file);
    for (const auto& id : naif_ids) {
        int naif_id = 0;
        try {
            naif_id = std::stoi(id);
        } catch (const std::exception& e) {
            std::cerr << "[ioccultcalc] Skipping invalid NAIF ID '" << id
                      << "': " << e.what() << "\n";
            continue;
        }
        bodies.add_spk_body(id, naif_id, kernel,
                            configured_body_physics(config, id));
    }
}

MutualOrbit configured_mutual_orbit(const core::IOCConfig& config,
                                    const std::string& base,
                                    const KeplerianElements& primary_elements) {
    MutualOrbit orbit;
    orbit.a_km = config.get<double>(base + ".orbit.a_km", 0.0);
    orbit.e = config.get<double>(base + ".orbit.e", 0.0);
    orbit.i_deg = config.get<double>(base + ".orbit.i_deg", 0.0);
    orbit.node_deg = config.get<double>(base + ".orbit.node_deg", 0.0);
    orbit.peri_deg = config.get<double>(base + ".orbit.peri_deg", 0.0);
    orbit.M_deg = config.get<double>(base + ".orbit.M_deg", 0.0);
    orbit.period_days = config.get<double>(base + ".orbit.period_days", 0.0);
    orbit.epoch = time::EpochTDB::from_mjd(config.get<double>(
        base + ".orbit.epoch_mjd", primary_elements.epoch.mjd()));
    const bool is_ecliptic =
        config.get<std::string>(base + ".orbit.plane", "equatorial") ==
        "ecliptic";
    orbit.piano = is_ecliptic ? astrometry::OrbitingChebyshevEphemeris::
                                    PianoRiferimento::Eclittico
                              : astrometry::OrbitingChebyshevEphemeris::
                                    PianoRiferimento::Equatoriale;
    return orbit;
}

/// Satellites given in system_bodies.<id> by their orbit around a loaded
/// primary.
void add_configured_satellites(const core::IOCConfig& config, BodySet& bodies) {
    for (const auto& id : config.get_keys("system_bodies")) {
        const std::string base = "system_bodies." + id;
        if (!config.has(base + ".orbit.a_km")) continue;
        const std::string primary_id =
            config.get<std::string>(base + ".primary", "");
        const PreparedBody* primary = bodies.find(primary_id);
        if (primary == nullptr || !primary->elements) {
            std::cout
                << "[sistema] " << id << ": il primario '" << primary_id
                << "' manca o non e' fra i corpi caricati. Corpo ignorato.\n";
            continue;
        }
        try {
            const MutualOrbit orbit =
                configured_mutual_orbit(config, base, *primary->elements);
            bodies.add_satellite(id, primary_id, orbit,
                                 configured_body_physics(config, id));
            std::cout << "[sistema] " << id << ": satellite di " << primary_id
                      << ", a=" << orbit.a_km << " km, P=" << orbit.period_days
                      << " d\n";
        } catch (const std::exception& e) {
            std::cout << "[sistema] " << id << ": " << e.what()
                      << ". Corpo ignorato.\n";
        }
    }
}

/// The filters block of the configuration, then the command-line filters over
/// it.
SearchSettings requested_search_settings(const po::variables_map& vm,
                                         const core::IOCConfig& config,
                                         const SearchSettings& defaults,
                                         double mag_limit) {
    SearchSettings settings = defaults;
    settings.max_mag_star = mag_limit;
    const auto from_config = [&](const char* key, double& field) {
        if (config.has(key)) field = config.get<double>(key, field);
    };
    from_config("filters.diameter_min_km", settings.min_asteroid_diameter_km);
    from_config("filters.diameter_max_km", settings.max_asteroid_diameter_km);
    from_config("filters.star_mag_max", settings.max_mag_star);
    from_config("filters.event_duration_s_min", settings.min_duration_s);
    from_config("filters.drop_mag_min", settings.min_mag_drop);
    from_config("filters.max_gaia_ruwe", settings.max_gaia_ruwe);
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
    return settings;
}

/// --covariance or 'covariance'; also when the .eq1 brought covariances.
std::optional<FallbackCovariance> requested_fallback_covariance(
    const std::string& covariance_file) {
    if (covariance_file.empty()) return std::nullopt;
    auto fallback = read_covariance_file(covariance_file);
    std::cout << "[ioccultcalc] covarianza da " << covariance_file << "\n";
    return fallback;
}

void report_uncertainty(const std::vector<Candidate>& candidates) {
    for (const auto& candidate : candidates) {
        const auto& params = candidate.params;
        if (params.nonlinearity_index <= 0.0) continue;
        std::cout << "[ioccultcalc] " << candidate.asteroid_id
                  << ": ellisse 1-sigma " << params.err_major.to_arcsec()
                  << "\" x " << params.err_minor.to_arcsec() << "\" @ PA "
                  << params.err_pa.to_deg() << "   cross-track "
                  << params.cross_track_uncertainty.to_km()
                  << " km   N=" << params.nonlinearity_index << "\n";
    }
}

void apply_requested_uncertainty(std::vector<Candidate>& candidates,
                                 const BodySet& bodies,
                                 const std::string& covariance_file,
                                 bool is_wanted, AstDynEngine& engine) {
    if (!is_wanted || candidates.empty()) return;
    try {
        apply_uncertainty(candidates, bodies,
                          requested_fallback_covariance(covariance_file),
                          engine);
        report_uncertainty(candidates);
    } catch (const io::OfflineModeError&) {
        throw;
    } catch (const std::exception& e) {
        std::cerr << "[ioccultcalc] Warning: covariance application failed ("
                  << e.what() << "). Results will have no uncertainty.\n";
    }
}

/// --only-observable: without it a search on (4337) returned six daytime paths
/// first.
void keep_observable(std::vector<Candidate>& candidates, Session& session) {
    if (candidates.empty()) return;
    const std::size_t found_count = candidates.size();
    candidates = filter_observable(candidates, session.planetary_ephemeris());
    std::cout << "[ioccultcalc] Osservabili " << candidates.size()
              << " eventi su " << found_count
              << " (Sole sotto -12 gradi, stella sopra 10 gradi)\n";
}

/// --star-offset-mas: shifts the star in RA (tests of the sensitivity to the
/// star position).
void shift_stars_in_ra(std::vector<Candidate>& candidates, double offset_mas) {
    if (offset_mas == 0.0) return;
    constexpr double kMasPerDegree = 3600000.0;
    for (auto& candidate : candidates) {
        const double offset_deg =
            offset_mas / kMasPerDegree / std::cos(candidate.star.dec.to_rad());
        candidate.star.ra = astrometry::RightAscension::from_deg(
            candidate.star.ra.to_deg() + offset_deg);
    }
}

/// One predicted event ready for export: the candidate, its body and its path.
struct PredictedEvent {
    Candidate candidate;
    AsteroidPhysics physics;
    KeplerianElements elements;
    ShadowPath path;
};

std::vector<PredictedEvent> predicted_events(
    const std::vector<Candidate>& candidates, const BodySet& bodies,
    Session& session) {
    std::vector<PredictedEvent> events;
    for (const auto& candidate : candidates) {
        PredictedEvent event{candidate, AsteroidPhysics{}, KeplerianElements{},
                             ShadowPath{}};
        event.physics.diameter_km = kDefaultAsteroidDiameterKm;
        if (const PreparedBody* body = bodies.find(candidate.asteroid_id)) {
            event.physics = body->physics;
            if (body->elements) event.elements = *body->elements;
        } else if (session.engine().has_orbit()) {
            event.elements = session.engine().orbit();
        }
        event.path = compute_shadow_path(candidate, event.physics.diameter_km,
                                         session.planetary_ephemeris());
        events.push_back(std::move(event));
    }
    return events;
}

/// Where the outputs go and what they are called.
struct OutputFiles {
    std::string directory;
    std::string prefix;
    std::string xml;
    std::string json;
    std::string svg;
    std::string kml;
    bool should_write_empty = false;

    [[nodiscard]] std::string in_directory(const std::string& name) const {
        return (std::filesystem::path(directory) / name).string();
    }
};

OutputFiles requested_outputs(const po::variables_map& vm,
                              const core::IOCConfig& config) {
    OutputFiles files;
    files.directory = vm.count("out-dir")
                          ? vm["out-dir"].as<std::string>()
                          : config.get<std::string>("out-dir", "");
    files.prefix =
        option_or_config<std::string>(vm, config, "prefix", "prefix", "occ");
    files.xml = vm.count("xml-output")
                    ? vm["xml-output"].as<std::string>()
                    : config.get<std::string>("xml-output", "");
    files.json = vm.count("json-output")
                     ? vm["json-output"].as<std::string>()
                     : config.get<std::string>("json-output", "");
    files.svg = vm.count("svg-output")
                    ? vm["svg-output"].as<std::string>()
                    : config.get<std::string>("svg-output", "");
    files.kml = vm.count("kml") ? vm["kml"].as<std::string>() : "";
    files.should_write_empty = config.get<bool>("output.write_empty", false);
    if (!files.directory.empty())
        std::filesystem::create_directories(files.directory);
    return files;
}

std::vector<OccultationEvent> occult_records(
    const std::vector<PredictedEvent>& events) {
    std::vector<Candidate> candidates;
    for (const auto& event : events) candidates.push_back(event.candidate);
    prefetch_star_photometry(candidates);
    std::vector<OccultationEvent> records;
    for (const auto& event : events)
        records.push_back(
            to_occult_event(event.candidate, event.elements, event.physics));
    return records;
}

/// A caller such as OccultWatcher reads the file after a zero exit code:
/// a file that could not be written is an error (exit 1), not a warning.
void report_written(bool is_written, std::size_t event_count,
                    const std::string& format, const std::string& path) {
    if (!is_written) throw std::runtime_error("cannot write " + path);
    std::cout << "[ioccultcalc] Saved " << event_count << " events" << format
              << " to " << path << "\n";
}

/// XML and JSON are independent: either one alone is written.
void write_event_files(const std::vector<PredictedEvent>& events,
                       const OutputFiles& files) {
    if (files.xml.empty() && files.json.empty()) return;
    const std::vector<OccultationEvent> records = occult_records(events);
    if (!files.xml.empty()) {
        const std::string xml_path = files.in_directory(files.xml);
        report_written(write_occelmnt_xml(records, xml_path), records.size(),
                       "", xml_path);
    }
    if (!files.json.empty()) {
        const std::string json_path = files.in_directory(files.json);
        report_written(write_events_json(records, json_path), records.size(),
                       " (JSON)", json_path);
    }
}

const std::vector<std::string> kMapColors = {"#ef4444", "#3b82f6", "#22c55e",
                                             "#eab308", "#8b5cf6"};

MapEntry map_entry(const PredictedEvent& event, std::size_t index) {
    return {event.path,
            event.candidate.asteroid_id + " - " +
                std::to_string(event.candidate.star.source_id),
            kMapColors[index % kMapColors.size()]};
}

/// Every path in one KML (--kml), one map with every event (--svg-output) and
/// one map per event in the output directory.
void write_maps(const std::vector<PredictedEvent>& events,
                const OutputFiles& files, const MapView& overview,
                Session& session) {
    std::vector<MapEntry> entries;
    for (std::size_t index = 0; index < events.size(); ++index)
        entries.push_back(map_entry(events[index], index));
    if (!files.kml.empty()) {
        const std::string kml_path = files.in_directory(files.kml);
        report_written(write_paths_kml(entries, kml_path), entries.size(),
                       " (KML)", kml_path);
    }
    if (!files.svg.empty()) {
        const std::string svg_path = files.in_directory(files.svg);
        report_written(write_map_svg(entries, svg_path, overview,
                                     session.planetary_ephemeris()),
                       entries.size(), " (SVG)", svg_path);
    }
    if (files.directory.empty()) return;
    constexpr double kSingleEventZoom = 4.0;
    for (std::size_t index = 0; index < events.size(); ++index) {
        const auto& candidate = events[index].candidate;
        std::stringstream name;
        name << files.prefix << "_" << candidate.asteroid_id << "_"
             << candidate.star.source_id << "_"
             << static_cast<int>(candidate.params.t_ca.mjd()) << ".svg";
        const MapView view{candidate.params.center_lat.to_deg(),
                           candidate.params.center_lon.to_deg(),
                           kSingleEventZoom};
        const std::string svg_path = files.in_directory(name.str());
        report_written(write_map_svg({entries[index]}, svg_path, view,
                                     session.planetary_ephemeris()),
                       1, " (SVG)", svg_path);
    }
}

void write_empty_event_files(const OutputFiles& files) {
    if (!files.should_write_empty) return;
    if (!files.xml.empty()) {
        const std::string xml_path = files.in_directory(files.xml);
        report_written(write_occelmnt_xml({}, xml_path), 0, " (write_empty)",
                       xml_path);
    }
    if (!files.json.empty()) {
        const std::string json_path = files.in_directory(files.json);
        report_written(write_events_json({}, json_path), 0,
                       " (write_empty, JSON)", json_path);
    }
}

}  // namespace

int run(int argc, char** argv) {
    const po::options_description options = cli_options();
    po::variables_map vm;
    try {
        po::store(po::parse_command_line(argc, argv, options), vm);
        po::notify(vm);
    } catch (const std::exception& e) {
        std::cerr << "Error parsing options: " << e.what() << "\n";
        return 1;
    }
    if (vm.count("help")) {
        std::cout << options << "\n";
        return 0;
    }

    // Phase 1: session (engine, planetary ephemeris, off-line mode).
    core::IOCConfig config;
    if (vm.count("conf")) config.load(vm["conf"].as<std::string>());
    const SessionOptions session_settings = session_options(vm);
    if (session_settings.is_offline)
        std::cout
            << "[ioccultcalc] modalita' off-line: nessun accesso alla rete\n";
    io::set_offline_mode(session_settings.is_offline);
    const StarSelection star_selection = parse_star_selection(
        vm.count("star") ? vm["star"].as<std::string>() : "");
    Session session(session_settings);

    // Phase 2: what to compute.
    initialize_stars(
        star_selection,
        config.get<std::string>("catalog_config", kDefaultStarCatalogJson));
    const std::vector<std::string> asteroid_ids =
        requested_asteroids(vm, config);
    const double start_jd = requested_start_jd(vm, config);
    const std::string system_kernel = vm.count("bsp")
                                          ? vm["bsp"].as<std::string>()
                                          : config.get<std::string>("bsp", "");
    const std::string system_ids =
        vm.count("system-ids") ? vm["system-ids"].as<std::string>()
                               : config.get<std::string>("system-ids", "");
    if ((asteroid_ids.empty() && system_ids.empty()) || start_jd == 0.0) {
        std::cerr << "Error: Missing asteroid list or jd-start (check CLI or "
                     "config file).\n";
        std::cout << options << "\n";
        return 1;
    }
    const TimeWindow window = TimeWindow::from_jd(
        start_jd, requested_duration_days(vm, config, start_jd));
    // Stars of a --star file were chosen by the caller: no magnitude cut unless
    // asked for.
    const double default_mag_limit =
        star_selection.star_file.empty() ? 15.0 : 99.0;
    const double mag_limit =
        option_or_config<double>(vm, config, "mag", "mag", default_mag_limit);
    const OutputFiles outputs = requested_outputs(vm, config);
    load_observatory_codes(config.get<std::string>("observatories.file", ""));

    // Phases 3-5: orbits, physical data, ephemerides.
    AsteroidSources sources = requested_asteroid_sources(
        vm, config, asteroid_ids.size(), session.is_offline());
    BodySet bodies(session.config(), window);
    add_asteroids(asteroid_ids, sources, bodies, session.config());
    const std::vector<std::string> naif_ids = parse_asteroid_list(system_ids);
    add_spk_bodies(system_kernel, naif_ids, config, bodies);
    add_configured_satellites(config, bodies);

    // Phase 6: search.
    const SearchSettings settings = requested_search_settings(
        vm, config, session.config().occultation_settings, mag_limit);
    const bool is_system_search = !system_kernel.empty() && !naif_ids.empty();
    std::cout << "[ioccultcalc] Ricerca occultazioni con magnitudine < "
              << settings.max_mag_star << "..." << std::endl;
    std::vector<Candidate> candidates =
        is_system_search
            ? find_spk_system_occultations(naif_ids, system_kernel, window,
                                           settings, session.engine())
            : find_occultations(bodies, settings, session.engine());
    std::cout << "[ioccultcalc] Trovate " << candidates.size()
              << " potenziali occultazioni." << std::endl;

    // Phase 7: uncertainty, from --covariance or from the covariances of the
    // .eq1. On by default, as in the app: an .eq1 with a covariance gives no
    // reason to write null uncertainties. physics.covariance:false turns it
    // off, except for an orbit given on the command line (--eq1,
    // --elements-dir), whose covariance is always used.
    const std::string covariance_file = option_or_config<std::string>(
        vm, config, "covariance", "covariance", "");
    const bool is_cli_orbit = vm.count("eq1") || vm.count("elements-dir");
    const bool is_uncertainty_wanted =
        !covariance_file.empty() ||
        ((config.get<bool>("physics.covariance", true) || is_cli_orbit) &&
         bodies.has_any_covariance());
    if (!is_uncertainty_wanted && !candidates.empty())
        std::cerr << "[ioccultcalc] Attenzione: nessuna covarianza dell'orbita "
                     "(ne' --covariance ne' .eq1 "
                     "con covarianza): le incertezze della traccia saranno "
                     "scritte a zero.\n";
    apply_requested_uncertainty(candidates, bodies, covariance_file,
                                is_uncertainty_wanted, session.engine());

    // Phase 8: filters on the found events.
    const bool has_site = vm.count("lat") && vm.count("lon");
    if (has_site)
        candidates = filter_near_observer(candidates, vm["lat"].as<double>(),
                                          vm["lon"].as<double>());
    if (vm["only-observable"].as<bool>()) keep_observable(candidates, session);
    if (star_selection.source_id)
        candidates = keep_star(candidates, *star_selection.source_id);
    shift_stars_in_ra(candidates, vm["star-offset-mas"].as<double>());
    if (vm["multibody"].as<bool>() && !candidates.empty())
        std::cerr << "[ioccultcalc] Warning: --multibody requested but not yet "
                     "implemented; using standard propagation.\n";

    // Phases 9-10: paths and export.
    if (candidates.empty()) {
        write_empty_event_files(outputs);
    } else {
        const auto events = predicted_events(candidates, bodies, session);
        write_event_files(events, outputs);
        const double site_latitude_deg =
            has_site ? vm["lat"].as<double>() : 0.0;
        const double site_longitude_deg =
            has_site ? vm["lon"].as<double>() : 0.0;
        const MapView overview{vm.count("map-lat") ? vm["map-lat"].as<double>()
                                                   : site_latitude_deg,
                               vm.count("map-lon") ? vm["map-lon"].as<double>()
                                                   : site_longitude_deg,
                               vm["zoom"].as<double>()};
        write_maps(events, outputs, overview, session);
    }
    shutdown_stars();
    return 0;
}

int main(int argc, char** argv) {
    // Exit codes: 0 done, 1 error, 3 refused network access in off-line mode.
    try {
        return run(argc, argv);
    } catch (const io::OfflineModeError& e) {
        std::cerr << "[ioccultcalc] ERRORE: " << e.what() << "\n";
        return 3;
    } catch (const std::exception& e) {
        std::cerr << "[ioccultcalc] ERRORE: " << e.what() << "\n";
        return 1;
    }
}

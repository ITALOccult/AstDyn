#include <iostream>
#include <map>

#include "astdyn/io/PathUtils.hpp"
#include "ioccultcalc_constants.hpp"
#include "astdyn/GaiaFprMerge.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// Everything needed to turn an asteroid number into a body of the set.
struct AsteroidSources {
    OrbitFiles orbit_files;
    AsteroidInfoTable info;
    std::string observations_dir;  ///< empty: no orbit fit
    io::HorizonsClient horizons;
    bool is_offline = false;
};

OrbitFiles requested_orbit_files(const CommandLine& cli,
                                 std::size_t asteroid_count, bool is_offline) {
    OrbitFiles files;
    files.is_offline = is_offline;
    files.elements_dir =
        option_or_key(cli, {"elements-dir", "objects.elements_dir"});
    if (!cli.vm.count("eq1")) return files;
    if (asteroid_count != 1)
        throw std::runtime_error("--eq1 needs exactly one --asteroid");
    files.single_eq1 = cli.vm["eq1"].as<std::string>();
    return files;
}

/// objects.observations_dir when diffcorr.enabled; empty: no orbit fit.
std::string fit_observations_dir(const core::IOCConfig& config) {
    const std::string observations_dir = io::expand_home(
        config.get<std::string>("objects.observations_dir", ""));
    const bool is_fit_enabled = config.get<bool>("diffcorr.enabled", false);
    if (is_fit_enabled && observations_dir.empty())
        std::cout << "[fit] ATTENZIONE: diffcorr.enabled=true ma "
                     "objects.observations_dir "
                     "non e' impostata: nessun fit verra' eseguito.\n";
    return is_fit_enabled ? observations_dir : "";
}

void requested_asteroid_sources(const CommandLine& cli,
                                std::size_t asteroid_count, bool is_offline,
                                AsteroidSources& sources) {
    sources.orbit_files =
        requested_orbit_files(cli, asteroid_count, is_offline);
    sources.is_offline = is_offline;
    sources.info = requested_asteroid_info(cli);
    sources.observations_dir = fit_observations_dir(cli.config);
}

/// The orbit fitted to the .rwo observations when a fit is configured.
void refine_when_configured(const std::string& id,
                            const AsteroidSources& sources,
                            const AstDynConfig& engine_config,
                            std::optional<LoadedOrbit>& orbit) {
    if (sources.observations_dir.empty()) return;
    orbit = fitted_or_given_orbit(
        *orbit, sources.observations_dir + "/" + id + ".rwo",
        with_given_diameter(engine_config, sources.info, id));
}

/// Phases 3-5 for one asteroid. @throws on any failure; the caller decides
/// whether to skip.
void add_one_asteroid(const std::string& id, AsteroidSources& sources,
                      BodySet& bodies, const AstDynConfig& engine_config) {
    auto orbit = load_orbit(id, sources.orbit_files, bodies.window().start,
                            sources.horizons);
    if (!orbit) {
        std::cerr << "[ioccultcalc] ERRORE: JPL Horizons non ha restituito "
                     "elementi per '"
                  << id << "'. L'asteroide sara' ignorato.\n";
        return;
    }
    refine_when_configured(id, sources, engine_config, orbit);
    const auto info = sources.info.find(id);
    const PhysicsSources physics_sources{
        info == sources.info.end() ? nullptr : &info->second, orbit->h_and_g,
        sources.is_offline};
    bodies.add_asteroid(
        id, *orbit,
        resolve_asteroid_physics(id, physics_sources, sources.horizons));
}

/// A failing asteroid is skipped, so one bad orbit does not stop a long
/// batch, except in off-line mode, where an incomplete data set is an error.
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
        } catch (const astdyn::gaia_fpr::MissingGaiaFprError&) {
            throw;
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

}  // namespace

void load_bodies(const Prediction& prediction) {
    const Targets& targets = prediction.targets;
    AsteroidSources sources;
    requested_asteroid_sources(prediction.cli, targets.asteroid_ids.size(),
                               prediction.session.is_offline(), sources);
    add_asteroids(targets.asteroid_ids, sources, prediction.bodies,
                  prediction.session.config());
    add_system_bodies(prediction);
}

AsteroidInfoTable requested_asteroid_info(const CommandLine& cli) {
    if (!cli.vm.count("asteroid-info")) return {};
    const std::string path = cli.vm["asteroid-info"].as<std::string>();
    auto info = read_asteroid_info(path);
    std::cout << "[ioccultcalc] dati fisici di " << info.size()
              << " asteroidi da " << path << "\n";
    return info;
}

AstDynConfig with_given_diameter(AstDynConfig config,
                                 const AsteroidInfoTable& info,
                                 const std::string& id) {
    const auto row = info.find(id);
    if (row != info.end())
        config.fit_target_diameter_km = row->second.diameter_km.value_or(0.0);
    return config;
}

int fit_failure_exit_code(const BodySet& bodies) {
    std::size_t failed_count = 0;
    for (const auto& id : bodies.ids()) {
        const PreparedBody* body = bodies.find(id);
        if (body && !body->fit.fit_failure.empty()) ++failed_count;
    }
    if (failed_count == 0) return 0;
    std::cerr << "[ioccultcalc] ATTENZIONE: fit richiesto e fallito per "
              << failed_count
              << " asteroidi: usata l'orbita data (orbit_used nel JSON)\n";
    return EXIT_FIT_FAILED;
}

}  // namespace ioccultcalc

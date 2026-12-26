#include "astdyn/pipeline/Session.hpp"

#include "astdyn/ephemeris/DE441Provider.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace astdyn::pipeline {

namespace {

AstDynConfig engine_config_without_file(const SessionOptions& options) {
    AstDynConfig config;
    config.ephemeris_file = default_planetary_ephemeris_path();
    config.ephemeris_type = EphemerisType::DE441;
    config.verbose = options.is_verbose;
    config.preferred_catalog = options.preferred_catalog;
    return config;
}

void apply_ephemeris_overrides(const SessionOptions& options,
                               AstDynEngine& engine) {
    if (options.planetary_ephemeris_file.empty() &&
        options.asteroid_ephemeris_file.empty())
        return;
    AstDynConfig config = engine.config();
    if (!options.planetary_ephemeris_file.empty())
        config.ephemeris_file = options.planetary_ephemeris_file;
    if (!options.asteroid_ephemeris_file.empty())
        config.asteroid_ephemeris_file = options.asteroid_ephemeris_file;
    engine.set_config(config);
}

void use_fit_options(const FitOptions& options, AstDynEngine& engine) {
    AstDynConfig config = engine.config();
    apply_fit_options(options, config);
    engine.set_config(config);
}

std::string find_observatory_catalog() {
    const std::string home = io::home_directory();
    const std::vector<std::string> candidates = {
        home + "/.ioccultcalc/observatories/ObsCodes.txt",
        home + "/.ioccultcalc/ObsCodes.txt", "ObsCodes.txt"};
    for (const auto& candidate : candidates) {
        if (std::ifstream(candidate).good()) return candidate;
    }
    return {};
}

}  // namespace

SessionEngine::SessionEngine(const SessionOptions& options)
    : is_offline_(options.is_offline) {
    io::set_offline_mode(core::Switch{is_offline_});
    if (options.config_file.empty())
        engine_.set_config(engine_config_without_file(options));
    else
        engine_.load_config(options.config_file);
    apply_ephemeris_overrides(options, engine_);
    if (options.fit) use_fit_options(*options.fit, engine_);
    if (is_offline_) {
        require_readable_file(engine_.config().ephemeris_file,
                              "planetary ephemeris");
        time::require_eop_file();
    }

    auto provider = std::make_shared<ephemeris::DE441Provider>(
        engine_.config().ephemeris_file);
    ephemeris::PlanetaryEphemeris::setGlobalProvider(provider);
    planetary_ephemeris_ =
        std::make_shared<ephemeris::PlanetaryEphemeris>(provider);
}

void Session::set_fit_options(const FitOptions& options) {
    use_fit_options(options, engine_);
}

void Session::set_star_options(const star::StarAnalysisOptions& options) {
    AstDynConfig config = engine_.config();
    config.occultation_settings.star_options = options;
    engine_.set_config(config);
}

std::string default_planetary_ephemeris_path() {
    const std::string home = io::home_directory();
    if (home.empty()) return {};
    const std::string directory = home + "/.ioccultcalc/ephemerides/";
    for (const char* name : {"de441.bsp", "de440_full.bsp", "de440s.bsp"}) {
        if (std::ifstream(directory + name).good()) return directory + name;
    }
    return directory + "de440s.bsp";
}

void warn_missing_observatory_catalog() {
    std::cout << "[osservatori] ATTENZIONE: catalogo MPC non trovato. Le "
                 "osservazioni saranno ridotte dal GEOCENTRO, perdendo la "
                 "parallasse topocentrica. Impostare 'observatories.file' "
                 "oppure collocare ObsCodes.txt in "
                 "~/.ioccultcalc/observatories/\n";
}

std::size_t load_observatory_codes(const std::string& file) {
    const std::string path =
        file.empty() ? find_observatory_catalog() : io::expand_home(file);
    if (path.empty()) {
        warn_missing_observatory_catalog();
        return 0;
    }
    try {
        const std::size_t count =
            observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
                path);
        std::cout << "[osservatori] " << count << " codici da " << path << "\n";
        return count;
    } catch (const std::exception& e) {
        std::cout << "[osservatori] ATTENZIONE: lettura fallita (" << e.what()
                  << "): riduzione dal geocentro\n";
        return 0;
    }
}

void require_readable_file(const std::string& path, const std::string& what) {
    if (!std::ifstream(io::expand_home(path)).good())
        throw std::runtime_error(what + " not found or unreadable: " + path);
}

}  // namespace astdyn::pipeline

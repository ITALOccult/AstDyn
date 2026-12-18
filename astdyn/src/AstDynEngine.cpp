/**
 * @file AstDynEngine.cpp
 * @brief AstDynEngine: construction, integrator and planetary ephemeris.
 */
#include "astdyn/AstDynEngine.hpp"

#include "astdyn/ephemeris/DE441Provider.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/GRKNIntegrator.hpp"
#include "astdyn/propagation/GaussIntegrator.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/RadauIntegrator.hpp"
#include "astdyn/propagation/saba4_integrator.hpp"
#include "astdyn/io/PathUtils.hpp"

#include <cstdlib>
#include <filesystem>
#include <mutex>
#include <system_error>

namespace astdyn {

using namespace propagation;

namespace {

/// The DE provider of the last file opened, shared by every engine: opening
/// a .bsp per engine was the cost of a search.
struct ProviderCache {
    std::mutex mutex;
    std::string path;
    std::shared_ptr<ephemeris::EphemerisProvider> provider;
};

ProviderCache& provider_cache() {
    static ProviderCache cache;
    return cache;
}

/// The DE provider of path, from the cache or opened; null if unreadable.
std::shared_ptr<ephemeris::EphemerisProvider> shared_provider(
    const std::string& path) {
    ProviderCache& cache = provider_cache();
    std::lock_guard lock(cache.mutex);
    if (cache.path == path) return cache.provider;
    try {
        auto provider = std::make_shared<ephemeris::DE441Provider>(path);
        cache.provider = provider;
        cache.path = path;
        return provider;
    } catch (...) {
        return nullptr;
    }
}

}  // namespace

std::string resolve_default_ephemeris_path() {
    if (const char* env = std::getenv("ASTDYN_EPHEMERIS_PATH");
        env != nullptr && *env != '\0') {
        return std::string(env);
    }
    if (const std::string home = io::home_directory(); !home.empty()) {
        const std::string dir = home + "/.ioccultcalc/ephemerides/";
        for (const char* name : {"de441.bsp", "de440s.bsp"}) {
            std::error_code ec;
            if (std::filesystem::exists(dir + name, ec)) return dir + name;
        }
        return dir + "de441.bsp";
    }
    return "de441.bsp";
}

AstDynEngine::AstDynEngine() : config_() {
    ephemeris_ = std::make_shared<ephemeris::PlanetaryEphemeris>();
    update_propagator();
}

AstDynEngine::AstDynEngine(const AstDynConfig& config) : config_(config) {
    ephemeris_ = std::make_shared<ephemeris::PlanetaryEphemeris>();
    update_propagator();
}

std::unique_ptr<Integrator> AstDynEngine::create_integrator() {
    const double step = config_.initial_step_size;
    const double tolerance = config_.tolerance;
    switch (config_.integrator_type) {
        case IntegratorType::RKF78:
            return std::make_unique<RKF78Integrator>(step, tolerance);
        case IntegratorType::SABA4:
            return std::make_unique<SABA4Integrator>(step, tolerance);
        case IntegratorType::GAUSS:
            return std::make_unique<GaussIntegrator>(
                GaussSettings{step, tolerance});
        case IntegratorType::RADAU:
            return std::make_unique<RadauIntegrator>(
                RadauSettings{step, tolerance});
        case IntegratorType::AAS:
            return create_aas_integrator();
        case IntegratorType::GRKN64:
            return std::make_unique<GRKNIntegrator>(
                GRKNSettings{tolerance, step});
        default:
            return std::make_unique<RK4Integrator>(step);
    }
}

std::unique_ptr<Integrator> AstDynEngine::create_aas_integrator() const {
    auto aas = std::make_unique<AASIntegrator>(
        config_.aas_precision,
        std::vector<double>{config_.propagator_settings.central_body_gm});
    aas->set_time_symmetric_step(config_.aas_time_symmetric);
    return aas;
}

void AstDynEngine::load_ephemeris_provider() {
    const bool is_de_file = config_.ephemeris_type == EphemerisType::DE441 &&
                            !config_.ephemeris_file.empty();
    const auto provider =
        is_de_file ? shared_provider(config_.ephemeris_file) : nullptr;
    // An unreadable file keeps the previous provider, as it always did.
    if (is_de_file && !provider) {
        ephemeris_loaded_ = false;
        return;
    }
    ephemeris_->setProvider(provider);
    ephemeris_loaded_ = provider != nullptr;
    // Callers in single-threaded contexts rely on the global provider for
    // astrometry; in multi-threaded use, pass the provider explicitly via
    // AstDynEngine::getEphemeris().
    ephemeris::PlanetaryEphemeris::setGlobalProvider(provider);
}

void AstDynEngine::update_propagator() {
    load_ephemeris_provider();
    // The top-level field only overrides when set: callers that configure the
    // SPK directly in propagator_settings (the app bridge does) must not have
    // it silently cleared, or the propagation falls back to the analytic
    // perturber table.
    if (!config_.asteroid_ephemeris_file.empty()) {
        config_.propagator_settings.asteroid_ephemeris_file =
            config_.asteroid_ephemeris_file;
    }
    propagator_ = std::make_shared<Propagator>(create_integrator(), ephemeris_,
                                               config_.propagator_settings);
    ca_detector_ = std::make_unique<close_approach::CloseApproachDetector>(
        propagator_, ephemeris_, config_.ca_settings);
}

}  // namespace astdyn

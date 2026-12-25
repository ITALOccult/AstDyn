#include <astdyn/catalog/gaia/unified_gaia_catalog.h>

#include "UnifiedCatalogConstants.hpp"
#include "UnifiedCatalogInfo.hpp"
#include "UnifiedCatalogState.hpp"
#include "UnifiedCorridor.hpp"
#include "UnifiedJsonConfig.hpp"

#include <iostream>
#include <stdexcept>

namespace ioc::gaia {

namespace {

using unified::Designation;

[[noreturn]] void throw_not_initialized() {
    throw std::runtime_error("Catalog not initialized");
}

/// Runs a query on another thread, reporting start and end.
template <class Query>
auto async_with_progress(Query query, ProgressCallback progress,
                         const char* start_text, const char* done_text) {
    return std::async(std::launch::async, [=]() {
        if (progress) progress(unified::PROGRESS_START, start_text);
        auto result = query();
        if (progress) progress(unified::PROGRESS_DONE, done_text);
        return result;
    });
}

}  // namespace

// ---------------------------------------------------------------------------
// UnifiedCatalogAccess
// ---------------------------------------------------------------------------

UnifiedCatalogAccess::UnifiedCatalogAccess() = default;
UnifiedCatalogAccess::~UnifiedCatalogAccess() = default;

UnifiedCatalogState& UnifiedCatalogAccess::state() const {
    if (!pimpl_) throw_not_initialized();
    return *pimpl_;
}

bool UnifiedCatalogAccess::isInitialized() const { return pimpl_ != nullptr; }

CatalogInfo UnifiedCatalogAccess::getCatalogInfo() const {
    return unified::catalog_info(state().config, state().backends);
}

CatalogStats UnifiedCatalogAccess::getStatistics() const {
    return unified::catalog_statistics(state().counters);
}

void UnifiedCatalogAccess::clearCache() {
    if (!pimpl_) return;
    unified::clear_backend_cache(pimpl_->backends, pimpl_->config.catalog_type);
}

// ---------------------------------------------------------------------------
// UnifiedCatalogLookups
// ---------------------------------------------------------------------------

std::optional<GaiaStar> UnifiedCatalogLookups::queryBySourceId(
    uint64_t source_id) const {
    return state().star_by_source_id(source_id);
}

std::optional<GaiaStar> UnifiedCatalogDesignations::queryBySAO(
    const std::string& sao_number) const {
    return state().star_by_designation(Designation::SAO, sao_number);
}

std::optional<GaiaStar> UnifiedCatalogDesignations::queryByTycho2(
    const std::string& tycho2_designation) const {
    return state().star_by_designation(Designation::TYC, tycho2_designation);
}

std::optional<GaiaStar> UnifiedCatalogDesignations::queryByHD(
    const std::string& hd_number) const {
    return state().star_by_designation(Designation::HD, hd_number);
}

std::optional<GaiaStar> UnifiedCatalogDesignations::queryByHipparcos(
    const std::string& hip_number) const {
    return state().star_by_designation(Designation::HIP, hip_number);
}

std::optional<GaiaStar> UnifiedCatalogLookups::queryByName(
    const std::string& common_name) const {
    return state().star_by_designation(Designation::NAME, common_name);
}

// ---------------------------------------------------------------------------
// UnifiedGaiaCatalog
// ---------------------------------------------------------------------------

std::unique_ptr<UnifiedGaiaCatalog> UnifiedGaiaCatalog::instance_{nullptr};
bool UnifiedGaiaCatalog::initialized_{false};

bool UnifiedGaiaCatalog::initialize(const std::string& json_config) {
    try {
        auto fields = unified::flat_json_fields(json_config);
        if (!instance_) {
            instance_ =
                std::unique_ptr<UnifiedGaiaCatalog>(new UnifiedGaiaCatalog());
            instance_->pimpl_ = std::make_unique<UnifiedCatalogState>();
        }
        if (!instance_->pimpl_->configure(fields)) return false;
        initialized_ = true;
        return true;
    } catch (const std::exception& error) {
        std::cerr << "Initialization failed: " << error.what() << std::endl;
        return false;
    }
}

UnifiedGaiaCatalog& UnifiedGaiaCatalog::getInstance() {
    if (!initialized_ || !instance_) {
        throw std::runtime_error(
            "UnifiedGaiaCatalog not initialized. Call initialize() first.");
    }
    return *instance_;
}

void UnifiedGaiaCatalog::shutdown() {
    if (!instance_) return;
    instance_.reset();
    initialized_ = false;
}

bool UnifiedGaiaCatalog::reconfigure(const std::string& json_config) {
    shutdown();
    return initialize(json_config);
}

std::vector<GaiaStar> UnifiedCatalogQueries::queryCone(
    const QueryParams& params) const {
    return state().cone(params);
}

std::future<std::vector<GaiaStar>> UnifiedCatalogQueries::queryAsync(
    const QueryParams& params, ProgressCallback progress_callback) const {
    return async_with_progress([this, params] { return queryCone(params); },
                               progress_callback, "Starting query...",
                               "Query completed");
}

std::vector<std::vector<GaiaStar>> UnifiedCatalogQueries::batchQuery(
    const std::vector<QueryParams>& param_list) const {
    std::vector<std::vector<GaiaStar>> results;
    results.reserve(param_list.size());
    for (const auto& params : param_list) results.push_back(queryCone(params));
    return results;
}

std::vector<GaiaStar> UnifiedCatalogQueries::queryCorridor(
    const CorridorQueryParams& params) const {
    UnifiedCatalogState& catalog = state();
    if (!checked(params)) {
        throw std::runtime_error("Invalid corridor query parameters");
    }
    return unified::stars_in_corridor(catalog, params);
}

std::vector<GaiaStar> UnifiedCatalogQueries::queryCorridorJSON(
    const std::string& json_config) const {
    return queryCorridor(CorridorQueryParams::fromJSON(json_config));
}

std::future<std::vector<GaiaStar>> UnifiedCatalogQueries::queryCorridorAsync(
    const CorridorQueryParams& params,
    ProgressCallback progress_callback) const {
    return async_with_progress(
        [this, params] { return queryCorridor(params); }, progress_callback,
        "Starting corridor query...", "Corridor query completed");
}

std::vector<GaiaStar> UnifiedCatalogQueries::queryOrbit(
    const OrbitQueryParams& params) const {
    if (!checked(params)) {
        throw std::runtime_error("Invalid orbit query parameters");
    }
    CorridorQueryParams corridor;
    corridor.width = params.width;
    corridor.max_magnitude = params.max_magnitude;
    corridor.max_cones = params.max_cones;
    corridor.path = sampleOrbitPath(params);
    if (corridor.path.size() >= 2) return queryCorridor(corridor);
    if (corridor.path.empty()) return {};
    QueryParams cone;
    cone.ra_center = corridor.path[0].ra;
    cone.dec_center = corridor.path[0].dec;
    cone.radius = params.width;
    cone.max_magnitude = params.max_magnitude;
    return queryCone(cone);
}

}  // namespace ioc::gaia

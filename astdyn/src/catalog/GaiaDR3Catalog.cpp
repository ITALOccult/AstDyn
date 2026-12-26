/**
 * @file GaiaDR3Catalog.cpp
 * @brief GaiaDR3Catalog lifecycle, spatial queries and source lookups over
 * UnifiedGaiaCatalog or a fixed star list.
 */

#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include "GaiaDR3CatalogImpl.hpp"
#include "GaiaDR3Upstream.hpp"
#include "GaiaStarList.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/core/ProcessWide.hpp"

#include <atomic>
#include <memory>
#include <mutex>
#include <string>

namespace astdyn::catalog {

namespace {

using namespace gaia_dr3;
using UnifiedCatalog = ioc::gaia::UnifiedGaiaCatalog;

/// The catalogue in use, replaced by initialize() and shutdown().
struct CurrentCatalog {
    std::mutex mutex;
    std::atomic<bool> is_initialized{false};
    std::unique_ptr<GaiaDR3Catalog> instance;
};

CurrentCatalog& current() { return core::process_wide<CurrentCatalog>(); }

/// The online backends swallow network errors into empty results, which in
/// off-line mode would look like "no star on the path".
void refuse_online_when_offline(const std::string& json_config) {
    bool is_online = json_config.find("online") != std::string::npos;
    if (io::is_offline_mode() && is_online)
        throw io::OfflineModeError("Gaia archive (online catalog backend)");
}

}  // namespace

// ---------------------------------------------------------------------------
// GaiaDR3CatalogBase
// ---------------------------------------------------------------------------

GaiaDR3CatalogBase::GaiaDR3CatalogBase() : impl_(std::make_unique<Impl>()) {}
GaiaDR3CatalogBase::~GaiaDR3CatalogBase() = default;

bool GaiaDR3CatalogBase::is_initialized() const noexcept {
    return impl_->initialized;
}

bool GaiaDR3CatalogBase::is_star_list() const noexcept {
    return impl_->star_list.has_value();
}

CatalogStats GaiaDR3CatalogBase::statistics() const noexcept {
    // Best-effort mapping; unmapped fields remain zero.
    if (impl_->star_list) return {};
    auto upstream_stats = upstream().getStatistics();
    CatalogStats out;
    out.total_queries = upstream_stats.total_queries;
    out.stars_returned = upstream_stats.total_stars_returned;
    out.avg_query_ms = upstream_stats.average_query_time_ms;
    out.cache_hit_rate = upstream_stats.cache_hit_rate;
    return out;
}

void GaiaDR3CatalogBase::clear_cache() noexcept {
    if (impl_->star_list) return;
    upstream().clearCache();
}

// ---------------------------------------------------------------------------
// GaiaDR3Catalog lifecycle
// ---------------------------------------------------------------------------

GaiaDR3Catalog::GaiaDR3Catalog() = default;
GaiaDR3Catalog::~GaiaDR3Catalog() = default;

void GaiaDR3Catalog::initialize(const std::string& json_config_path) {
    std::lock_guard<std::mutex> lock(current().mutex);
    refuse_online_when_offline(json_config_path);
    if (!UnifiedCatalog::initialize(json_config_path)) {
        throw CatalogError(
            "GaiaDR3Catalog: failed to initialize from config: " +
            json_config_path);
    }
    auto& instance = current().instance;
    if (!instance) instance.reset(new GaiaDR3Catalog());
    instance->impl_->initialized = true;
    instance->impl_->star_list.reset();
    current().is_initialized.store(true, std::memory_order_release);
}

void GaiaDR3Catalog::initialize_from_stars(std::vector<Star> stars) {
    std::lock_guard<std::mutex> lock(current().mutex);
    auto& instance = current().instance;
    if (!instance) instance.reset(new GaiaDR3Catalog());
    instance->impl_->initialized = true;
    instance->impl_->star_list = std::move(stars);
    current().is_initialized.store(true, std::memory_order_release);
}

GaiaDR3Catalog& GaiaDR3Catalog::instance() {
    if (!current().is_initialized.load(std::memory_order_acquire))
        throw CatalogNotInitialized{};
    std::lock_guard<std::mutex> lock(current().mutex);
    if (!current().instance) throw CatalogNotInitialized{};
    return *current().instance;
}

void GaiaDR3Catalog::shutdown() noexcept {
    std::lock_guard<std::mutex> lock(current().mutex);
    auto& instance = current().instance;
    if (!instance) return;
    // Uninitialized before destruction, against concurrent access.
    current().is_initialized.store(false, std::memory_order_release);
    if (!instance->impl_->star_list) UnifiedCatalog::shutdown();
    instance.reset();
}

// ---------------------------------------------------------------------------
// Spatial queries and lookups
// ---------------------------------------------------------------------------

std::vector<Star> GaiaDR3Queries::query_cone(const ConeQuery& params) const {
    if (impl_->star_list) {
        PathBand band{{{params.ra.to_deg(), params.dec.to_deg()}},
                      params.radius.to_deg(),
                      params.max_magnitude};
        return stars_near_path(*impl_->star_list, band);
    }
    return stars_from_gaia(upstream().queryCone(to_gaia(params)));
}

std::vector<Star> GaiaDR3Queries::query_corridor(
    const CorridorQuery& params) const {
    if (impl_->star_list) {
        PathBand band{corridor_path(params), params.width.to_deg(),
                      params.max_magnitude};
        return stars_near_path(*impl_->star_list, band);
    }
    return stars_from_gaia(upstream().queryCorridor(to_gaia(params)));
}

std::vector<Star> GaiaDR3Queries::query_orbit(
    const OrbitQuery& params, ProgressCallback /*progress*/) const {
    if (impl_->star_list) {
        PathBand band{ioc::gaia::sampleOrbitPath(to_gaia(params)),
                      params.width.to_deg(), params.max_magnitude};
        return stars_near_path(*impl_->star_list, band);
    }
    return stars_from_gaia(upstream().queryOrbit(to_gaia(params)));
}

std::optional<Star> GaiaDR3Queries::by_source_id(int64_t source_id) const {
    if (impl_->star_list) {
        if (const Star* star = find_in_list(*impl_->star_list, source_id))
            return *star;
        return std::nullopt;
    }
    return upstream_star([source_id](const UnifiedCatalog& catalog) {
        return catalog.queryBySourceId(static_cast<uint64_t>(source_id));
    });
}

std::optional<Star> GaiaDR3Queries::by_name(const std::string& name) const {
    if (impl_->star_list) return std::nullopt;
    return upstream_star([&name](const UnifiedCatalog& catalog) {
        return catalog.queryByName(name);
    });
}

}  // namespace astdyn::catalog

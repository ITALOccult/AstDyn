#include "UnifiedBackends.hpp"

#include "UnifiedCatalogConstants.hpp"

#include <astdyn/catalog/gaia/concurrent_multifile_catalog_v2.h>
#include <astdyn/catalog/gaia/gaia_mag18_catalog.h>
#include <astdyn/catalog/gaia/gaia_mag18_catalog_v2.h>
#include <astdyn/catalog/gaia/gaia_sqlite_catalog.h>

// GaiaClient is deprecated for applications; it remains the online backend.
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif
#include <astdyn/catalog/gaia/gaia_client.h>

#include <algorithm>
#include <stdexcept>

namespace ioc::gaia::unified {

namespace {

template <class Catalog>
std::vector<GaiaStar> plain_cone(const std::unique_ptr<Catalog>& catalog,
                                 const QueryParams& params) {
    if (!catalog) return {};
    return catalog->queryCone(params.ra_center, params.dec_center,
                              params.radius);
}

template <class Catalog>
std::vector<GaiaStar> magnitude_cone(const std::unique_ptr<Catalog>& catalog,
                                     const QueryParams& params) {
    if (!catalog) return {};
    return catalog->queryCone(params.ra_center, params.dec_center,
                              params.radius, params.max_magnitude);
}

template <class Catalog>
std::optional<GaiaStar> catalog_source_id(
    const std::unique_ptr<Catalog>& catalog, uint64_t source_id) {
    if (!catalog) return std::nullopt;
    return catalog->queryBySourceId(source_id);
}

void drop_fainter(std::vector<GaiaStar>& stars, double max_magnitude) {
    stars.erase(std::remove_if(stars.begin(), stars.end(),
                               [&](const GaiaStar& star) {
                                   return star.phot_g_mean_mag > max_magnitude;
                               }),
                stars.end());
}

std::vector<GaiaStar> compressed_cone(const CatalogBackends& backends,
                                      const QueryParams& params) {
    if (backends.compressed_v2) {
        auto stars = backends.compressed_v2->queryCone(
            params.ra_center, params.dec_center, params.radius, 0);
        if (params.max_magnitude < COMPRESSED_FILTER_LIMIT_G)
            drop_fainter(stars, params.max_magnitude);
        return stars;
    }
    if (!backends.compressed_v1) return {};
    return backends.compressed_v1->queryCone(params.ra_center,
                                             params.dec_center, params.radius);
}

std::optional<GaiaStar> compressed_source_id(const CatalogBackends& backends,
                                             uint64_t source_id) {
    if (backends.compressed_v2)
        return backends.compressed_v2->queryBySourceId(source_id);
    if (backends.compressed_v1)
        return backends.compressed_v1->queryBySourceId(source_id);
    return std::nullopt;
}

std::optional<GaiaStar> online_source_id(const CatalogBackends& backends,
                                         uint64_t source_id) {
    if (!backends.online) return std::nullopt;
    auto stars =
        backends.online->queryBySourceIds({static_cast<int64_t>(source_id)});
    if (stars.empty()) return std::nullopt;
    return stars[0];
}

}  // namespace

std::vector<GaiaStar> backend_cone(const CatalogBackends& backends,
                                   CatalogType type,
                                   const QueryParams& params) {
    switch (type) {
        case CatalogType::MULTIFILE_V2:
            return plain_cone(backends.multifile, params);
        case CatalogType::COMPRESSED_V2:
            return compressed_cone(backends, params);
        case CatalogType::ONLINE_ESA:
            return magnitude_cone(backends.online, params);
        case CatalogType::SQLITE_DR3:
            return magnitude_cone(backends.sqlite, params);
        case CatalogType::ONLINE_VIZIER:
            throw std::runtime_error("VizieR support not yet implemented");
    }
    return {};
}

std::optional<GaiaStar> backend_source_id(const CatalogBackends& backends,
                                          CatalogType type,
                                          uint64_t source_id) {
    switch (type) {
        case CatalogType::MULTIFILE_V2:
            return catalog_source_id(backends.multifile, source_id);
        case CatalogType::COMPRESSED_V2:
            return compressed_source_id(backends, source_id);
        case CatalogType::ONLINE_ESA:
            return online_source_id(backends, source_id);
        case CatalogType::SQLITE_DR3:
            return catalog_source_id(backends.sqlite, source_id);
        case CatalogType::ONLINE_VIZIER:
            return std::nullopt;
    }
    return std::nullopt;
}

void clear_backend_cache(CatalogBackends& backends, CatalogType type) {
    if (type == CatalogType::MULTIFILE_V2 && backends.multifile)
        backends.multifile->clearCache();
}

}  // namespace ioc::gaia::unified

#ifdef __clang__
#pragma clang diagnostic pop
#endif

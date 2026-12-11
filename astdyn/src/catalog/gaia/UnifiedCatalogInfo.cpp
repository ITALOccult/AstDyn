#include "UnifiedCatalogInfo.hpp"

#include "UnifiedCatalogConstants.hpp"

#include <astdyn/catalog/gaia/gaia_sqlite_catalog.h>

namespace ioc::gaia::unified {

namespace {

struct InfoRow {
    CatalogType type;
    const char* name;
    const char* version;
    double magnitude_limit;
    bool is_online;
};

const InfoRow INFO_ROWS[] = {
    {CatalogType::MULTIFILE_V2, "Multi-File Gaia DR3 V2", "2.0",
     FAINT_LIMIT_G, false},
    {CatalogType::COMPRESSED_V2, "Compressed Gaia DR3 V2", "2.0",
     COMPRESSED_LIMIT_G, false},
    {CatalogType::ONLINE_ESA, "ESA Gaia Archive", "DR3", FAINT_LIMIT_G, true},
    {CatalogType::SQLITE_DR3, "Gaia DR3 SQLite (Occult Pro)", "DR3",
     FAINT_LIMIT_G, false},
    {CatalogType::ONLINE_VIZIER, "VizieR Gaia DR3", "DR3", FAINT_LIMIT_G,
     true},
};

}  // namespace

CatalogInfo catalog_info(const GaiaCatalogConfig& config,
                         const CatalogBackends& backends) {
    CatalogInfo info;
    for (const InfoRow& row : INFO_ROWS) {
        if (row.type != config.catalog_type) continue;
        info.catalog_name = row.name;
        info.version = row.version;
        info.magnitude_limit = row.magnitude_limit;
        info.is_online = row.is_online;
    }
    bool is_sqlite = config.catalog_type == CatalogType::SQLITE_DR3;
    if (is_sqlite && backends.sqlite)
        info.total_stars = backends.sqlite->getTotalStars();
    info.available_fields = {"source_id",        "ra",
                             "dec",              "phot_g_mean_mag",
                             "phot_bp_mean_mag", "phot_rp_mean_mag",
                             "parallax"};
    return info;
}

CatalogStats catalog_statistics(const UnifiedQueryCounters& counters) {
    CatalogStats stats;
    stats.total_queries = counters.total_queries.load();
    stats.total_stars_returned = counters.total_stars_returned.load();
    if (stats.total_queries > 0) {
        stats.average_query_time_ms =
            counters.total_query_time_ms.load() / stats.total_queries;
    }
    stats.cache_hit_rate = PLACEHOLDER_CACHE_HIT_RATE;
    stats.memory_used_mb = PLACEHOLDER_MEMORY_MB;
    stats.disk_cache_used_mb = 0;
    return stats;
}

}  // namespace ioc::gaia::unified

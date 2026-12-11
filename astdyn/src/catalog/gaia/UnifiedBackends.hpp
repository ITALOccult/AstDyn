#pragma once
/// The catalogues UnifiedGaiaCatalog can read, and their dispatch by type.

#include <astdyn/catalog/gaia/unified_gaia_catalog.h>

#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace ioc_gaialib {
class GaiaMag18Catalog;
}

namespace ioc::gaia {

class ConcurrentMultiFileCatalogV2;
class Mag18CatalogV2;
class GaiaSqliteCatalog;
class GaiaClient;

namespace unified {

using CatalogType = GaiaCatalogConfig::CatalogType;

/// The opened catalogues; only the one of the configured type is asked.
struct CatalogBackends {
    CatalogBackends();
    ~CatalogBackends();

    std::unique_ptr<ConcurrentMultiFileCatalogV2> multifile;
    std::unique_ptr<ioc_gaialib::GaiaMag18Catalog> compressed_v1;
    std::unique_ptr<Mag18CatalogV2> compressed_v2;
    std::unique_ptr<GaiaSqliteCatalog> sqlite;
    std::unique_ptr<GaiaClient> online;
};

/// Each opener reports its failure on stderr and returns false.
bool open_multifile(CatalogBackends& backends, const GaiaCatalogConfig& config);
bool open_compressed(CatalogBackends& backends, const std::string& path);
bool open_sqlite(CatalogBackends& backends, const std::string& path);
/// The online client uses the configured timeout and, when given, the
/// configured server URL.
bool open_online(CatalogBackends& backends, const GaiaCatalogConfig& config);

/// Stars of the cone from the catalogue of `type`, before the common
/// magnitude and parallax filters. Throws for VizieR (not implemented).
std::vector<GaiaStar> backend_cone(const CatalogBackends& backends,
                                   CatalogType type,
                                   const QueryParams& params);

/// The star with this source_id in the catalogue of `type`.
std::optional<GaiaStar> backend_source_id(const CatalogBackends& backends,
                                          CatalogType type,
                                          uint64_t source_id);

/// Drops cached chunks; only the multi-file catalogue keeps any.
void clear_backend_cache(CatalogBackends& backends, CatalogType type);

}  // namespace unified
}  // namespace ioc::gaia

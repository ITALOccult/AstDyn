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

#include <cstdlib>
#include <iostream>

namespace ioc::gaia::unified {

CatalogBackends::CatalogBackends() = default;
CatalogBackends::~CatalogBackends() = default;

namespace {

void report_failure(const char* what, const std::exception& error) {
    std::cerr << "Failed to initialize " << what << ": " << error.what()
              << std::endl;
}

/// sqlite3_open does not expand '~': configs stay portable (~/.catalog/...).
std::string home_expanded(const std::string& path) {
    if (path.empty() || path[0] != '~') return path;
    const char* home = std::getenv("HOME");
    return home ? std::string(home) + path.substr(1) : path;
}

bool open_compressed_v1(CatalogBackends& backends, const std::string& path) {
    backends.compressed_v1 =
        std::make_unique<ioc_gaialib::GaiaMag18Catalog>(path);
    if (!backends.compressed_v1->isLoaded()) {
        std::cerr << "Failed to initialize compressed catalog: " << path
                  << " is neither a V2 nor a V1 catalog" << std::endl;
        backends.compressed_v1.reset();
        return false;
    }
    std::cout << "Loaded Gaia Compressed V1 catalog (no proper motions)"
              << std::endl;
    return true;
}

}  // namespace

bool open_multifile(CatalogBackends& backends,
                    const GaiaCatalogConfig& config) {
    try {
        backends.multifile = std::make_unique<ConcurrentMultiFileCatalogV2>(
            config.multifile_directory, config.max_cached_chunks);
        return true;
    } catch (const std::exception& error) {
        report_failure("multi-file catalog", error);
        return false;
    }
}

bool open_compressed(CatalogBackends& backends, const std::string& path) {
    try {
        // open() instead of the throwing constructor: a file that is not
        // V2 (other magic) must reach the V1 reader.
        auto catalog = std::make_unique<Mag18CatalogV2>();
        if (!catalog->open(path) || catalog->getTotalStars() == 0)
            return open_compressed_v1(backends, path);
        backends.compressed_v2 = std::move(catalog);
        std::cout << "Loaded Gaia Compressed V2 catalog: " << path
                  << std::endl;
        return true;
    } catch (const std::exception& error) {
        report_failure("compressed catalog", error);
        return false;
    }
}

bool open_sqlite(CatalogBackends& backends, const std::string& db_path) {
    try {
        std::string path = home_expanded(db_path);
        backends.sqlite = std::make_unique<GaiaSqliteCatalog>(path);
        if (!backends.sqlite->isOpen()) return false;
        std::cout << "Loaded Gaia SQLite DR3 catalog: " << path << std::endl;
        return true;
    } catch (const std::exception& error) {
        report_failure("SQLite catalog", error);
        return false;
    }
}

bool open_online(CatalogBackends& backends, const GaiaCatalogConfig& config) {
    try {
        backends.online = std::make_unique<GaiaClient>();
        backends.online->setTimeout(config.timeout_seconds);
        if (!config.server_url.empty())
            backends.online->setTapUrl(config.server_url);
        return true;
    } catch (const std::exception& error) {
        report_failure("online client", error);
        return false;
    }
}

}  // namespace ioc::gaia::unified

#ifdef __clang__
#pragma clang diagnostic pop
#endif

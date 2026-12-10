/**
 * @file gaia_catalog_defaults.h
 * @brief Defaults of the local Gaia catalogs (constants only).
 */
#ifndef IOC_GAIA_CATALOG_DEFAULTS_H
#define IOC_GAIA_CATALOG_DEFAULTS_H

namespace ioc::gaia {

/// Faintest G magnitude returned by a cone search of the SQLite catalog.
inline constexpr double SQLITE_CONE_MAX_MAG = 21.0;

/// Decompressed chunks kept in memory by ConcurrentMultiFileCatalogV2.
inline constexpr unsigned MULTIFILE_CACHED_CHUNKS = 50;

}  // namespace ioc::gaia

#endif  // IOC_GAIA_CATALOG_DEFAULTS_H

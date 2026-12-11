#pragma once
/// Descriptions and statistics of a configured UnifiedGaiaCatalog.

#include "UnifiedCatalogState.hpp"

namespace ioc::gaia::unified {

/// Name, version, limits and fields of the configured catalogue.
CatalogInfo catalog_info(const GaiaCatalogConfig& config,
                         const CatalogBackends& backends);

/// Query counts and mean time; cache and memory figures are placeholders.
CatalogStats catalog_statistics(const UnifiedQueryCounters& counters);

}  // namespace ioc::gaia::unified

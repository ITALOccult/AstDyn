#pragma once
/// Stars along a corridor, found through a set of covering cone queries.

#include "UnifiedCatalogState.hpp"

#include <vector>

namespace ioc::gaia::unified {

/// Stars within params.width of the path, each once, at most max_results
/// (0 = no limit). Prints the number of cones used on stdout.
std::vector<GaiaStar> stars_in_corridor(UnifiedCatalogState& state,
                                        const CorridorQueryParams& params);

}  // namespace ioc::gaia::unified

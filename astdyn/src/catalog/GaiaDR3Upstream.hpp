#pragma once
/// Answers from the UnifiedGaiaCatalog singleton in astdyn::catalog types.

#include "GaiaStarConversion.hpp"

#include <astdyn/catalog/gaia/unified_gaia_catalog.h>

#include <optional>

namespace astdyn::catalog::gaia_dr3 {

inline ioc::gaia::UnifiedGaiaCatalog& upstream() {
    return ioc::gaia::UnifiedGaiaCatalog::getInstance();
}

/// One star looked up in the backing catalogue by `lookup(catalog)`.
template <class Lookup>
std::optional<Star> upstream_star(Lookup lookup) {
    auto result = lookup(upstream());
    if (!result) return std::nullopt;
    return star_from_gaia(*result);
}

}  // namespace astdyn::catalog::gaia_dr3

#pragma once
/// What GaiaDR3Catalog holds besides the UnifiedGaiaCatalog singleton.

#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include <optional>
#include <vector>

namespace astdyn::catalog {

struct GaiaDR3CatalogBase::Impl {
    bool initialized = false;
    /// Set by initialize_from_stars(): queries never reach UnifiedGaiaCatalog.
    std::optional<std::vector<Star>> star_list;
};

}  // namespace astdyn::catalog

/**
 * @file CatalogManager.hpp
 * @brief Factory and manager for stellar catalogs.
 */

#ifndef ASTDYN_CATALOG_MANAGER_HPP
#define ASTDYN_CATALOG_MANAGER_HPP

#include "astdyn/catalog/StellarCatalog.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/catalog/UCAC4Catalog.hpp"
#include "astdyn/catalog/Tycho2Catalog.hpp"
#include "astdyn/catalog/HipparcosCatalog.hpp"
#include "astdyn/core/ProcessWide.hpp"
#include <memory>
#include <string>
#include <map>

namespace astdyn::catalog {

/**
 * @brief Manages access to different stellar catalogs.
 */
class CatalogManager {
public:
    static CatalogManager& instance() {
        return core::process_wide<CatalogManager>();
    }

    /**
     * @brief Returns the preferred catalog based on a string identifier.
     */
    StellarCatalog* get_catalog(const std::string& type = "gaia_dr3") {
        if (type == "gaia_dr3") return instance_or_null<GaiaDR3Catalog>();
        if (type == "ucac4") return instance_or_null<UCAC4Catalog>();
        if (type == "tycho2") return instance_or_null<Tycho2Catalog>();
        if (type == "hipparcos") return instance_or_null<HipparcosCatalog>();
        return nullptr;
    }

private:
    /// The catalog singleton, or nullptr when it cannot be opened.
    template <typename Catalog>
    static StellarCatalog* instance_or_null() {
        try {
            return &Catalog::instance();
        } catch (...) {
            return nullptr;
        }
    }

    template <typename State>
    friend State& core::process_wide();
    CatalogManager() = default;
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_MANAGER_HPP

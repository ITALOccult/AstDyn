/**
 * @file Tycho2Catalog.hpp
 * @brief Tycho-2 stellar catalog interface (stub implementation)
 *
 * Tycho-2 contains ~2.5 million stars with positions, proper motions,
 * and BT/VT photometry. Useful for occultation work involving bright stars
 * (V < 12) not well-covered by Gaia DR3 due to saturation.
 *
 * This is a stub that implements the StellarCatalog interface.
 * A full implementation requires the Tycho-2 catalog files available from:
 * https://cdsarc.cds.unistra.fr/viz-bin/cat/I/259
 *
 * @note Call initialize(path_to_tycho2_dir) before use.
 */

#ifndef ASTDYN_CATALOG_TYCHO2_CATALOG_HPP
#define ASTDYN_CATALOG_TYCHO2_CATALOG_HPP

#include "astdyn/catalog/StubCatalog.hpp"
#include <stdexcept>

namespace astdyn::catalog {

struct Tycho2NotInitialized : std::runtime_error {
    Tycho2NotInitialized()
        : std::runtime_error(
              "Tycho2Catalog: not initialized — call initialize() first") {}
};

/**
 * @brief Tycho-2 stellar catalog (stub).
 *
 * Usage:
 * @code
 *   Tycho2Catalog::initialize("/path/to/tycho2/");
 *   auto& cat = Tycho2Catalog::instance();
 *   auto stars = cat.query_cone(query);
 * @endcode
 *
 * Not implemented yet (every query returns no star):
 *  - cone search: main table (tyc2.dat) lookup by HEALPix zone;
 *  - source_id: decode TYC1-TYC2-TYC3;
 *  - name: cross-match via Hipparcos or HD number.
 */
class Tycho2Catalog final
    : public StubCatalog<Tycho2Catalog, Tycho2NotInitialized> {
    friend class StubCatalog<Tycho2Catalog, Tycho2NotInitialized>;
    Tycho2Catalog() = default;
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_TYCHO2_CATALOG_HPP

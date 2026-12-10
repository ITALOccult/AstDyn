/**
 * @file UCAC4Catalog.hpp
 * @brief UCAC4 stellar catalog interface (stub implementation)
 *
 * UCAC4 (USNO CCD Astrograph Catalog, 4th release) contains ~113 million
 * stars with positions, proper motions, and photometry. It is particularly
 * useful for occultation work involving bright stars not well-covered by
 * Gaia DR3 (e.g., stars brighter than G ≈ 13).
 *
 * This is a stub that implements the StellarCatalog interface.
 * A full implementation requires the UCAC4 binary data files available from:
 * https://cdsarc.cds.unistra.fr/viz-bin/cat/I/322A
 *
 * @note Populate by calling initialize(path_to_ucac4_dir) before use.
 */

#ifndef ASTDYN_CATALOG_UCAC4_CATALOG_HPP
#define ASTDYN_CATALOG_UCAC4_CATALOG_HPP

#include "astdyn/catalog/StubCatalog.hpp"
#include <stdexcept>

namespace astdyn::catalog {

/**
 * @brief Exception thrown when the UCAC4 catalog has not been initialized.
 */
struct UCAC4NotInitialized : std::runtime_error {
    UCAC4NotInitialized()
        : std::runtime_error(
              "UCAC4Catalog: not initialized — call initialize() first") {}
};

/**
 * @brief UCAC4 stellar catalog (stub).
 *
 * Usage:
 * @code
 *   UCAC4Catalog::initialize("/path/to/ucac4/");
 *   auto& cat = UCAC4Catalog::instance();
 *   auto stars = cat.query_cone(query);
 * @endcode
 *
 * Not implemented yet (every query returns no star):
 *  - cone and corridor search over the binary zone files (u4b/);
 *  - source_id: the zone and record it encodes;
 *  - name: cross-identifications (HD, HIP, Tycho-2).
 */
class UCAC4Catalog final
    : public StubCatalog<UCAC4Catalog, UCAC4NotInitialized> {
    friend class StubCatalog<UCAC4Catalog, UCAC4NotInitialized>;
    UCAC4Catalog() = default;
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_UCAC4_CATALOG_HPP

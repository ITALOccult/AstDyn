/**
 * @file HipparcosCatalog.hpp
 * @brief Hipparcos stellar catalog interface (stub implementation)
 *
 * The Hipparcos catalog contains ~118,000 stars with highly accurate
 * astrometry (parallax, proper motion) in the ICRS frame. Useful for
 * occultation work with bright stars (V < 9) and for astrometric calibration.
 *
 * This is a stub that implements the StellarCatalog interface.
 * A full implementation requires the Hipparcos catalog files available from:
 * https://cdsarc.cds.unistra.fr/viz-bin/cat/I/239
 *
 * @note Call initialize(path_to_hipparcos_dir) before use.
 */

#ifndef ASTDYN_CATALOG_HIPPARCOS_CATALOG_HPP
#define ASTDYN_CATALOG_HIPPARCOS_CATALOG_HPP

#include "astdyn/catalog/StubCatalog.hpp"
#include <stdexcept>

namespace astdyn::catalog {

struct HipparcosNotInitialized : std::runtime_error {
    HipparcosNotInitialized()
        : std::runtime_error(
              "HipparcosCatalog: not initialized — call initialize() first") {}
};

/**
 * @brief Hipparcos stellar catalog (stub).
 *
 * Usage:
 * @code
 *   HipparcosCatalog::initialize("/path/to/hipparcos/");
 *   auto& cat = HipparcosCatalog::instance();
 *   auto stars = cat.query_cone(query);
 * @endcode
 *
 * Not implemented yet (every query returns no star):
 *  - cone search: hip_main.dat sequential or indexed lookup;
 *  - source_id (the HIP number): binary search in sorted hip_main.dat;
 *  - name: lookup by HD/Bayer/Flamsteed designation.
 */
class HipparcosCatalog final
    : public StubCatalog<HipparcosCatalog, HipparcosNotInitialized> {
    friend class StubCatalog<HipparcosCatalog, HipparcosNotInitialized>;
    HipparcosCatalog() = default;
};

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_HIPPARCOS_CATALOG_HPP

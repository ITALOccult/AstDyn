#pragma once
/// Gaia archive queries of the star analysis (internal): the whole DR3 row
/// of a star, and its Hipparcos-2 and Tycho-2 counterparts.

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/star/StarDataProvider.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace astdyn::star::archive {

/// gaia_source with astrophysical_parameters (radius_flame,
/// radius_gspphot) of one source; nothing if the archive has no such
/// source. Throws on network errors and in off-line mode.
[[nodiscard]] std::optional<catalog::Star> gaia_dr3_star(
    std::int64_t source_id);

/// The Hipparcos-2 and Tycho-2 stars Gaia DR3 cross-matched to the source.
/// Throws on network errors and in off-line mode.
[[nodiscard]] std::vector<ReferenceStar> reference_stars(
    std::int64_t source_id);

}  // namespace astdyn::star::archive

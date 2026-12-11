#pragma once
/// Queries on a fixed star list (GaiaDR3Catalog::initialize_from_stars).

#include "astdyn/catalog/CatalogTypes.hpp"

#include <astdyn/catalog/gaia/types.h>

#include <cstdint>
#include <vector>

namespace astdyn::catalog::gaia_dr3 {

/// A corridor around a path, with the magnitude limit.
struct PathBand {
    std::vector<ioc::gaia::CelestialPoint> path;
    double width_deg;
    double max_magnitude;
};

/// Listed stars within the band; a star without a G magnitude is kept,
/// since the caller listed it explicitly.
std::vector<Star> stars_near_path(const std::vector<Star>& stars,
                                  const PathBand& band);

/// The listed star with this source_id, or nullptr.
const Star* find_in_list(const std::vector<Star>& stars, int64_t source_id);

}  // namespace astdyn::catalog::gaia_dr3

#include "GaiaStarList.hpp"

#include "astdyn/catalog/CatalogLimits.hpp"

#include <astdyn/catalog/gaia/unified_gaia_catalog.h>

#include <algorithm>

namespace astdyn::catalog::gaia_dr3 {

namespace {

bool is_within_magnitude(const Star& star, double max_magnitude) {
    return star.g_mag >= MISSING_MAGNITUDE || star.g_mag <= max_magnitude;
}

}  // namespace

std::vector<Star> stars_near_path(const std::vector<Star>& stars,
                                  const PathBand& band) {
    std::vector<Star> near;
    for (const auto& star : stars) {
        const double distance_deg = ioc::gaia::distanceToPath(
            star.ra.to_deg(), star.dec.to_deg(), band.path);
        if (distance_deg <= band.width_deg &&
            is_within_magnitude(star, band.max_magnitude))
            near.push_back(star);
    }
    return near;
}

const Star* find_in_list(const std::vector<Star>& stars, int64_t source_id) {
    const auto it = std::find_if(
        stars.begin(), stars.end(),
        [source_id](const Star& s) { return s.source_id == source_id; });
    return it == stars.end() ? nullptr : &*it;
}

}  // namespace astdyn::catalog::gaia_dr3

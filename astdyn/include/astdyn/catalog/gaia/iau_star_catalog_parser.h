#pragma once

#include <astdyn/catalog/gaia/common_star_names.h>
#include <string>
#include <memory>

namespace ioc::gaia {

/**
 * @brief Parser for official IAU Catalog of Star Names (IAU-CSN)
 *
 * This class loads and parses the official IAU star names catalog
 * to provide comprehensive cross-match information including
 * Flamsteed numbers, Bayer designations, and proper names.
 */
class IAUStarCatalogParser {
public:
    /**
     * @brief Load IAU catalog from JSON file
     * @param json_file_path Path to IAU-CSN.json file
     * @return True if loading was successful
     */
    static bool loadFromJSON(const std::string& json_file_path,
                             CommonStarNames& star_names);

    /**
     * @brief Get number of stars loaded from IAU catalog
     */
    static size_t getLoadedStarsCount() { return loaded_stars_count_; }

    /// How many stars have each designation.
    struct DesignationStats {
        size_t total_stars = 0;
        size_t stars_with_hr = 0;
        size_t stars_with_hd = 0;
        size_t stars_with_hip = 0;
        size_t stars_with_flamsteed = 0;
        size_t stars_with_bayer = 0;
    };

    /**
     * @brief Get statistics about loaded catalog
     */
    struct CatalogStats : DesignationStats {
        size_t stars_with_proper_names = 0;
        size_t exoplanet_host_stars = 0;
    };

    static CatalogStats getStatistics() { return catalog_stats_; }

private:
    static size_t loaded_stars_count_;
    static CatalogStats catalog_stats_;
};

}  // namespace ioc::gaia
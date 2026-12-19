/**
 * @file StarDiameterEstimate.hpp
 * @brief The apparent diameter of a star, with its error and where it
 * comes from.
 */

#ifndef ASTDYN_STAR_STAR_DIAMETER_ESTIMATE_HPP
#define ASTDYN_STAR_STAR_DIAMETER_ESTIMATE_HPP

#include "astdyn/catalog/CatalogTypes.hpp"
#include "astdyn/star/StarOptions.hpp"

#include <string>

namespace astdyn::star {

/// Apparent diameter [mas]; 0 with method "none" when unknown.
struct DiameterEstimate {
    double value_mas = 0.0;
    double error_mas = 0.0;
    /// "csv", "flame", "gspphot" or "none".
    std::string method = "none";
};

/**
 * @brief The diameter @p source asks for, from the columns of the star file.
 *
 * A Gaia radius needs the parallax (StarDiameter.hpp); its error is then the
 * parallax's relative error, the radius error being unknown to the file.
 * `automatic` takes diameter_mas, else radius_flame (the one Occult4 uses),
 * else radius_gspphot.
 */
[[nodiscard]] DiameterEstimate star_diameter(const catalog::Star& star,
                                             DiameterSource source);

/// Sets the diameter of every star to the one @p source gives, so that the
/// shadow width follows the option.
void apply_diameter_source(std::vector<catalog::Star>& stars,
                           DiameterSource source);

}  // namespace astdyn::star

#endif  // ASTDYN_STAR_STAR_DIAMETER_ESTIMATE_HPP

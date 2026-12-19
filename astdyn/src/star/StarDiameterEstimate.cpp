#include "astdyn/star/StarDiameterEstimate.hpp"

#include "astdyn/astrometry/StarDiameter.hpp"

namespace astdyn::star {
namespace {

DiameterEstimate from_column(const catalog::StarSize& size) {
    if (!size.diameter_mas) return {};
    return {*size.diameter_mas, size.diameter_error_mas.value_or(0.0), "csv"};
}

DiameterEstimate from_radius(const catalog::Star& star,
                             const std::optional<double>& radius_solar,
                             const std::string& method) {
    const double parallax_mas = star.parallax.to_mas();
    if (!radius_solar || parallax_mas <= 0.0) return {};
    const double value_mas = astrometry::angular_diameter_from_radius_mas(
        *radius_solar, parallax_mas);
    return {value_mas, value_mas * star.parallax_error_mas / parallax_mas,
            method};
}

DiameterEstimate first_known(const catalog::Star& star) {
    const auto& size = star.details.size;
    if (auto csv = from_column(size); csv.method != "none") return csv;
    if (auto flame = from_radius(star, size.radius_flame, "flame");
        flame.method != "none")
        return flame;
    return from_radius(star, size.radius_gspphot, "gspphot");
}

}  // namespace

DiameterEstimate star_diameter(const catalog::Star& star,
                               DiameterSource source) {
    const auto& size = star.details.size;
    switch (source) {
        case DiameterSource::csv:
            return from_column(size);
        case DiameterSource::flame:
            return from_radius(star, size.radius_flame, "flame");
        case DiameterSource::gspphot:
            return from_radius(star, size.radius_gspphot, "gspphot");
        case DiameterSource::none:
            return {};
        case DiameterSource::automatic:
            break;
    }
    return first_known(star);
}

void apply_diameter_source(std::vector<catalog::Star>& stars,
                           DiameterSource source) {
    for (auto& star : stars)
        star.angular_diameter_mas = star_diameter(star, source).value_mas;
}

}  // namespace astdyn::star

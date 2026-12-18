#include "astdyn/astrometry/StarDiameter.hpp"

#include "astdyn/astrometry/StarDiameterConstants.hpp"
#include "astdyn/core/Constants.hpp"

namespace astdyn::astrometry {
namespace {

constexpr double MAS_TO_RAD =
    constants::ARCSEC_TO_RAD / constants::MAS_PER_ARCSEC;

}  // namespace

double shadow_width_km(double asteroid_diameter_km, double star_diameter_mas,
                       double geocentric_distance_au) {
    const double star_width_km =
        star_diameter_mas * MAS_TO_RAD * geocentric_distance_au * constants::AU;
    return asteroid_diameter_km + star_width_km;
}

/// Parallax in mas is 1 AU seen from the star, so the diameter 2 R subtends
/// 2 R / 1 AU times the parallax.
double angular_diameter_from_radius_mas(double radius_solar,
                                        double parallax_mas) {
    if (parallax_mas <= 0.0) return 0.0;
    return DIAMETERS_PER_RADIUS * radius_solar * constants::R_SUN_AU *
           parallax_mas;
}

}  // namespace astdyn::astrometry

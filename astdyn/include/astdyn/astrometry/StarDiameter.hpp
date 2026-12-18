/**
 * @file StarDiameter.hpp
 * @brief Apparent diameter of the occulted star and the shadow width it gives.
 *
 * A star of angular diameter theta casts, behind an asteroid at distance
 * Delta, a shadow wider than the asteroid by theta * Delta. Occult4 writes
 * that widened value in the diameter field of the occelmnt <Object> record
 * and measures the path error in it: on Hristo Pavlov's 98 OWC predictions of
 * 1 December 2026 the field is always the asteroid diameter plus the star
 * diameter of the <Star> record projected at the asteroid's distance (for
 * 2016 YE10: 5.3 km + 1.0 mas at 4.5166 AU = 8.576 km).
 */

#ifndef ASTDYN_ASTROMETRY_STAR_DIAMETER_HPP
#define ASTDYN_ASTROMETRY_STAR_DIAMETER_HPP

namespace astdyn::astrometry {

/// Shadow width [km]: the asteroid diameter plus the star's apparent diameter
/// at the asteroid's geocentric distance. A star diameter of 0 means unknown.
[[nodiscard]] double shadow_width_km(double asteroid_diameter_km,
                                     double star_diameter_mas,
                                     double geocentric_distance_au);

/// Angular diameter [mas] of a star of radius @p radius_solar (solar radii,
/// as Gaia DR3 radius_flame or radius_gspphot) at parallax @p parallax_mas;
/// 0 without parallax.
[[nodiscard]] double angular_diameter_from_radius_mas(double radius_solar,
                                                      double parallax_mas);

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_STAR_DIAMETER_HPP

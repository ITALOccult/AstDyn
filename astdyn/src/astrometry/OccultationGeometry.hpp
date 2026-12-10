#ifndef ASTDYN_SRC_ASTROMETRY_OCCULTATION_GEOMETRY_HPP
#define ASTDYN_SRC_ASTROMETRY_OCCULTATION_GEOMETRY_HPP

/**
 * @file OccultationGeometry.hpp
 * @brief Fundamental-plane geometry of an occultation: shadow axis, its
 *        velocity and its curvature (internal to OccultationLogic).
 */

#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"

#include <Eigen/Dense>

namespace astdyn::astrometry::occultation {

/// Unit vector of an equatorial direction.
[[nodiscard]] Eigen::Vector3d unit_vector(double ra_rad, double dec_rad);

/// Place and hourly rates of the body read from a Chebyshev segment.
[[nodiscard]] AsteroidSighting sighting_at(
    const catalog::ChebyshevSegment& segment, double jd);

/// Shadow axis (xi, eta) and impact parameter on the fundamental plane.
[[nodiscard]] OccultationParameters fundamental_plane_geometry(
    const SkyDirection& star, const SkyDirection& asteroid,
    const physics::Distance& distance);

/// Velocity of the shadow on the fundamental plane and its position angle.
void set_shadow_velocity(OccultationParameters& params,
                         const Declination& star_dec,
                         const AsteroidSighting& asteroid);

/// Samples xi and eta around the closest approach and fits a cubic, filling
/// the higher-order terms of `params`. The segment is needed because the
/// geometry must be evaluated at several instants: the analytic derivatives
/// alone only describe the tangent.
void set_higher_order_motion(OccultationParameters& params,
                             const catalog::ChebyshevSegment& segment,
                             const SkyDirection& star);

}  // namespace astdyn::astrometry::occultation

#endif  // ASTDYN_SRC_ASTROMETRY_OCCULTATION_GEOMETRY_HPP

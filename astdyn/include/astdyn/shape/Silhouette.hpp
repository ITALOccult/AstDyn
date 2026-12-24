#pragma once
/**
 * @file Silhouette.hpp
 * @brief The outline of a body seen from the star, on the fundamental plane.
 *
 * Plane coordinates are (xi, eta) in km: xi to the east, eta to the north,
 * on the ICRS equator, as in OccultationParameters. The silhouette is the
 * union of the projected triangles, so bodies need not be convex.
 */

#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/shape/ShapeModel.hpp"

#include <vector>

namespace astdyn::shape {

using PlanePoint = Eigen::Vector2d;

/// A model with its size: vertices from the uniform-density centre, in km.
struct SizedBody {
    SpinState spin;
    Mesh mesh_km;
};

/// The body at the size DAMIT gives, for a calibrated model.
[[nodiscard]] SizedBody calibrated_body(const ShapeModel& model);

/// The body scaled so that its mean projected area is that of a disc of
/// @p diameter_km, for a model without a size of its own.
[[nodiscard]] SizedBody scaled_body(const ShapeModel& model,
                                    double diameter_km);

/// From where and when the body is seen.
struct Viewpoint {
    astrometry::SkyDirection star;  ///< ICRS
    /// Julian Date (UTC) at the body: instant of the event less the light
    /// time. DAMIT does not state its time scale; TDB would turn a body of
    /// 5 hours by 1.4 degrees.
    double body_jd = 0.0;
};

/// The mesh on the fundamental plane.
struct ProjectedMesh {
    std::vector<PlanePoint> points_km;
    std::vector<Face> faces;
};

/// @p body seen from @p viewpoint, turned by @p extra_phase_deg more.
[[nodiscard]] ProjectedMesh projected(const SizedBody& body,
                                      const Viewpoint& viewpoint,
                                      double extra_phase_deg = 0.0);

/// Outer boundary of the union of the triangles, anticlockwise, not closed.
[[nodiscard]] std::vector<PlanePoint> outline(const ProjectedMesh& mesh);

/// The points of the silhouette furthest to the left and to the right of a
/// motion along the unit vector @p along.
struct LimbPoints {
    PlanePoint left_km;
    PlanePoint right_km;
};
[[nodiscard]] LimbPoints limb_points(const ProjectedMesh& mesh,
                                     const Eigen::Vector2d& along);

/// The unit vector to the left of @p along.
[[nodiscard]] Eigen::Vector2d left_of(const Eigen::Vector2d& along);

/// Length covered by the silhouette on the line parallel to @p along that
/// passes @p offset_km to the left of the centre. Gaps of a concave outline
/// do not count.
[[nodiscard]] double chord_km(const ProjectedMesh& mesh,
                              const Eigen::Vector2d& along, double offset_km);

}  // namespace astdyn::shape

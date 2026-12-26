#include "astdyn/shape/Silhouette.hpp"

#include "ShapeConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/shape/MeshGeometry.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::shape {

namespace {

SizedBody body_of_scale(const ShapeModel& model, double km_per_unit) {
    SizedBody body{model.spin, model.mesh};
    const Eigen::Vector3d centre = uniform_density_centre(model.mesh);
    for (auto& vertex : body.mesh_km.vertices)
        vertex = km_per_unit * (vertex - centre);
    return body;
}

/// Rotation angle at @p body_jd. Whole turns are dropped first: they are
/// tens of thousands and would cost digits.
double phase_rad(const SpinState& spin, double body_jd) {
    const double days = body_jd - spin.reference_jd;
    const double turns = days * HOURS_PER_DAY / spin.period_h;
    return spin.phase_deg * constants::DEG_TO_RAD +
           constants::TWO_PI * (turns - std::floor(turns)) +
           HALF * spin.yorp_rad_day2 * days * days;
}

Eigen::Matrix3d body_to_icrs(const SpinState& spin, double angle_rad) {
    using Eigen::AngleAxisd;
    using Eigen::Vector3d;
    const double colatitude_rad =
        (QUARTER_TURN_DEG - spin.pole_latitude_deg) * constants::DEG_TO_RAD;
    return (AngleAxisd(constants::OBLIQUITY_ECLIPJ2000, Vector3d::UnitX()) *
            AngleAxisd(spin.pole_longitude_deg * constants::DEG_TO_RAD,
                       Vector3d::UnitZ()) *
            AngleAxisd(colatitude_rad, Vector3d::UnitY()) *
            AngleAxisd(angle_rad, Vector3d::UnitZ()))
        .toRotationMatrix();
}

/// The axes of the fundamental plane.
struct PlaneAxes {
    Eigen::Vector3d east;
    Eigen::Vector3d north;
};

PlaneAxes plane_axes(const astrometry::SkyDirection& star) {
    const double ra = star.ra.to_rad();
    const double dec = star.dec.to_rad();
    return {{-std::sin(ra), std::cos(ra), 0.0},
            {-std::sin(dec) * std::cos(ra), -std::sin(dec) * std::sin(ra),
             std::cos(dec)}};
}

/// Axes of the plane of the sky seen from the turned body.
static PlaneAxes axes_in_body(const SizedBody& body, const Viewpoint& viewpoint,
                              double extra_phase_deg) {
    const double angle_rad = phase_rad(body.spin, viewpoint.body_jd) +
                             extra_phase_deg * constants::DEG_TO_RAD;
    const Eigen::Matrix3d to_body =
        body_to_icrs(body.spin, angle_rad).transpose();
    const PlaneAxes axes = plane_axes(viewpoint.star);
    return {to_body * axes.east, to_body * axes.north};
}

}  // namespace

SizedBody calibrated_body(const ShapeModel& model) {
    return body_of_scale(model, 1.0);
}

SizedBody scaled_body(const ShapeModel& model, double diameter_km) {
    return body_of_scale(model,
                         diameter_km / mean_projected_diameter(model.mesh));
}

ProjectedMesh projected(const SizedBody& body, const Viewpoint& viewpoint,
                        double extra_phase_deg) {
    const PlaneAxes axes = axes_in_body(body, viewpoint, extra_phase_deg);
    ProjectedMesh mesh{{}, body.mesh_km.faces};
    mesh.points_km.reserve(body.mesh_km.vertices.size());
    for (const auto& vertex : body.mesh_km.vertices)
        mesh.points_km.emplace_back(vertex.dot(axes.east),
                                    vertex.dot(axes.north));
    return mesh;
}

Eigen::Vector2d left_of(const Eigen::Vector2d& along) {
    return {-along.y(), along.x()};
}

LimbPoints limb_points(const ProjectedMesh& mesh,
                       const Eigen::Vector2d& along) {
    const Eigen::Vector2d left = left_of(along);
    const auto [right_limb, left_limb] = std::minmax_element(
        mesh.points_km.begin(), mesh.points_km.end(),
        [&](const PlanePoint& a, const PlanePoint& b) {
            return a.dot(left) < b.dot(left);
        });
    return {*left_limb, *right_limb};
}

}  // namespace astdyn::shape

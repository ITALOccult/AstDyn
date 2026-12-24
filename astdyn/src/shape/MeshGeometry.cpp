#include "astdyn/shape/MeshGeometry.hpp"

#include "ShapeConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/shape/Silhouette.hpp"

#include <cmath>

namespace astdyn::shape {

namespace {

/// Six times the volume of the tetrahedron between a face and the origin.
double triple_product(const Mesh& mesh, const Face& face) {
    return mesh.vertices[face[0]].dot(
        mesh.vertices[face[1]].cross(mesh.vertices[face[2]]));
}

/// Point @p index of MEAN_AREA_DIRECTIONS spread evenly on the unit sphere.
Eigen::Vector3d even_direction(int index) {
    const double z = 1.0 - (2.0 * index + 1.0) / MEAN_AREA_DIRECTIONS;
    const double ring_radius = std::sqrt(1.0 - z * z);
    const double angle_rad = GOLDEN_ANGLE_RAD * index;
    return {ring_radius * std::cos(angle_rad),
            ring_radius * std::sin(angle_rad), z};
}

ProjectedMesh projected_along(const Mesh& mesh,
                              const Eigen::Vector3d& direction) {
    const Eigen::Vector3d helper = std::abs(direction.z()) < NEAR_POLE_Z
                                       ? Eigen::Vector3d::UnitZ()
                                       : Eigen::Vector3d::UnitX();
    const Eigen::Vector3d first = direction.cross(helper).normalized();
    const Eigen::Vector3d second = direction.cross(first);
    ProjectedMesh flat{{}, mesh.faces};
    for (const auto& vertex : mesh.vertices)
        flat.points_km.emplace_back(vertex.dot(first), vertex.dot(second));
    return flat;
}

/// Area of a silhouette from chords at the middle of equal strips.
double projected_area(const ProjectedMesh& flat) {
    const Eigen::Vector2d along = Eigen::Vector2d::UnitX();
    const LimbPoints limbs = limb_points(flat, along);
    const double strip =
        (limbs.left_km.y() - limbs.right_km.y()) / MEAN_AREA_LINES;
    double length = 0.0;
    for (int i = 0; i < MEAN_AREA_LINES; ++i)
        length +=
            chord_km(flat, along, limbs.right_km.y() + strip * (i + HALF));
    return length * strip;
}

}  // namespace

double signed_volume(const Mesh& mesh) {
    double sum = 0.0;
    for (const auto& face : mesh.faces) sum += triple_product(mesh, face);
    return sum / TETRAHEDRON_DIVISOR;
}

Eigen::Vector3d uniform_density_centre(const Mesh& mesh) {
    Eigen::Vector3d moment = Eigen::Vector3d::Zero();
    double sum = 0.0;
    for (const auto& face : mesh.faces) {
        const double weight = triple_product(mesh, face);
        moment += weight * (mesh.vertices[face[0]] + mesh.vertices[face[1]] +
                            mesh.vertices[face[2]]);
        sum += weight;
    }
    return moment / (sum * TETRAHEDRON_VERTICES);
}

double mean_projected_diameter(const Mesh& mesh) {
    double sum = 0.0;
    for (int i = 0; i < MEAN_AREA_DIRECTIONS; ++i)
        sum += projected_area(projected_along(mesh, even_direction(i)));
    return 2.0 * std::sqrt(sum / MEAN_AREA_DIRECTIONS / constants::PI);
}

}  // namespace astdyn::shape

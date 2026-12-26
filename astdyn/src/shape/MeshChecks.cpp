#include "MeshChecks.hpp"

#include "ShapeConstants.hpp"
#include "astdyn/shape/MeshGeometry.hpp"

#include <algorithm>

namespace astdyn::shape {

namespace {

/// Whether every corner of @p face is one of the vertices of the mesh.
bool is_on_existing_vertices(const Face& face, std::size_t vertex_count) {
    return std::all_of(face.begin(), face.end(), [&](int vertex) {
        return vertex >= 0 && static_cast<std::size_t>(vertex) < vertex_count;
    });
}

/// Every vertex a number, every face on vertices that exist.
bool is_consistent(const Mesh& mesh) {
    const bool has_numbers = std::all_of(
        mesh.vertices.begin(), mesh.vertices.end(),
        [](const Eigen::Vector3d& vertex) { return vertex.allFinite(); });
    return has_numbers &&
           std::all_of(
               mesh.faces.begin(), mesh.faces.end(), [&](const Face& face) {
                   return is_on_existing_vertices(face, mesh.vertices.size());
               });
}

}  // namespace

std::runtime_error malformed(const std::string& source_name,
                             const std::string& reason) {
    return std::runtime_error(source_name + ": " + reason);
}

Mesh checked(Mesh mesh, const std::string& source_name) {
    if (!is_consistent(mesh))
        throw malformed(source_name, "face or vertex that is not valid");
    if (mesh.faces.size() <= VERTICES_PER_FACE || signed_volume(mesh) == 0.0)
        throw malformed(source_name, "mesh that encloses no volume");
    return mesh;
}

}  // namespace astdyn::shape

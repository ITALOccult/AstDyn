/// Union of the projected triangles on an integer grid (Boost.Polygon).
///
/// Boost.Geometry with floating point coordinates lost whole pieces of the
/// union in 73 of 1015 silhouettes: neighbouring triangles of a mesh share
/// edges exactly, the worst case for it. On a grid they stay shared.

#include "ShapeConstants.hpp"
#include "astdyn/shape/Silhouette.hpp"

#include <algorithm>
#include <boost/polygon/polygon.hpp>
#include <cmath>

namespace astdyn::shape {

namespace {

namespace bp = boost::polygon;
using GridPoint = bp::point_data<int>;
using GridPolygon = bp::polygon_data<int>;

/// Grid steps in one kilometre: the body spans GRID_HALF_SPAN either way.
double grid_steps_per_km(const ProjectedMesh& mesh) {
    double reach_km = 0.0;
    for (const auto& point : mesh.points_km)
        reach_km = std::max(reach_km, point.cwiseAbs().maxCoeff());
    return reach_km > 0.0 ? GRID_HALF_SPAN / reach_km : 1.0;
}

std::vector<GridPoint> grid_points(const ProjectedMesh& mesh,
                                   double steps_per_km) {
    std::vector<GridPoint> points;
    points.reserve(mesh.points_km.size());
    for (const auto& point : mesh.points_km)
        points.emplace_back(
            static_cast<int>(std::lround(point.x() * steps_per_km)),
            static_cast<int>(std::lround(point.y() * steps_per_km)));
    return points;
}

std::vector<GridPolygon> triangle_union(const std::vector<Face>& faces,
                                        const std::vector<GridPoint>& points) {
    bp::polygon_set_data<int> covered;
    for (const auto& face : faces) {
        const std::array<GridPoint, VERTICES_PER_FACE> corners = {
            points[face[0]], points[face[1]], points[face[2]]};
        GridPolygon triangle(corners.begin(), corners.end());
        if (bp::area(triangle) > 0.0) covered.insert(triangle);
    }
    std::vector<GridPolygon> pieces;
    covered.get(pieces);
    return pieces;
}

double signed_area(const std::vector<PlanePoint>& contour) {
    double twice_area = 0.0;
    for (std::size_t i = 0; i < contour.size(); ++i) {
        const PlanePoint& next = contour[(i + 1) % contour.size()];
        twice_area += contour[i].x() * next.y() - next.x() * contour[i].y();
    }
    return HALF * twice_area;
}

/// Back to km, anticlockwise and without the repeated closing point.
std::vector<PlanePoint> plane_contour(const GridPolygon& polygon,
                                      double steps_per_km) {
    std::vector<PlanePoint> contour;
    for (const auto& point : polygon)
        contour.push_back(PlanePoint(point.x(), point.y()) / steps_per_km);
    if (contour.size() > 1 && contour.front() == contour.back())
        contour.pop_back();
    if (signed_area(contour) < 0.0)
        std::reverse(contour.begin(), contour.end());
    return contour;
}

}  // namespace

std::vector<PlanePoint> outline(const ProjectedMesh& mesh) {
    const double steps_per_km = grid_steps_per_km(mesh);
    const auto pieces =
        triangle_union(mesh.faces, grid_points(mesh, steps_per_km));
    if (pieces.empty()) return {};
    const auto largest =
        std::max_element(pieces.begin(), pieces.end(),
                         [](const GridPolygon& a, const GridPolygon& b) {
                             return bp::area(a) < bp::area(b);
                         });
    return plane_contour(*largest, steps_per_km);
}

}  // namespace astdyn::shape

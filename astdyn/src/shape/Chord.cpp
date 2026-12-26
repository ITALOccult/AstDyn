#include "astdyn/shape/Silhouette.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::shape {

namespace {

/// Stretch of a line covered by one triangle.
struct Interval {
    double start_km;
    double end_km;
};

/// A point seen from a line: position along it and height above it.
struct LinePoint {
    double along_km;
    double height_km;
};

void widen(Interval& interval, const LinePoint& from, const LinePoint& to) {
    if ((from.height_km > 0.0) == (to.height_km > 0.0)) return;
    const double fraction =
        from.height_km / (from.height_km - to.height_km);
    const double crossing_km =
        from.along_km + fraction * (to.along_km - from.along_km);
    interval.start_km = std::min(interval.start_km, crossing_km);
    interval.end_km = std::max(interval.end_km, crossing_km);
}

/// Empty (start after end) when the triangle does not reach the line.
Interval covered_by(const Face& face, const std::vector<LinePoint>& points) {
    Interval interval{HUGE_VAL, -HUGE_VAL};
    widen(interval, points[face[0]], points[face[1]]);
    widen(interval, points[face[1]], points[face[2]]);
    widen(interval, points[face[2]], points[face[0]]);
    return interval;
}

double union_length_km(std::vector<Interval>& intervals) {
    std::sort(intervals.begin(), intervals.end(),
              [](const Interval& a, const Interval& b) {
                  return a.start_km < b.start_km;
              });
    double length_km = 0.0;
    double covered_to_km = -HUGE_VAL;
    for (const auto& interval : intervals) {
        const double start_km = std::max(interval.start_km, covered_to_km);
        length_km += std::max(0.0, interval.end_km - start_km);
        covered_to_km = std::max(covered_to_km, interval.end_km);
    }
    return length_km;
}

/// @p points seen from the line along @p along at @p offset_km.
static std::vector<LinePoint> line_points(
    const std::vector<Eigen::Vector2d>& points_km, const Eigen::Vector2d& along,
    double offset_km) {
    const Eigen::Vector2d left = left_of(along);
    std::vector<LinePoint> points;
    points.reserve(points_km.size());
    for (const auto& point : points_km)
        points.push_back({point.dot(along), point.dot(left) - offset_km});
    return points;
}

}  // namespace

double chord_km(const ProjectedMesh& mesh, const Eigen::Vector2d& along,
                double offset_km) {
    const auto points = line_points(mesh.points_km, along, offset_km);
    std::vector<Interval> intervals;
    for (const auto& face : mesh.faces) {
        const Interval interval = covered_by(face, points);
        if (interval.start_km < interval.end_km) intervals.push_back(interval);
    }
    return union_length_km(intervals);
}

}  // namespace astdyn::shape

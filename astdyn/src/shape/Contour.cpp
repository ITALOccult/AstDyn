#include "ShapeConstants.hpp"
#include "astdyn/shape/PhaseReliability.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::shape {

namespace {

PlanePoint box_centre(const std::vector<PlanePoint>& points) {
    PlanePoint low = points.front();
    PlanePoint high = points.front();
    for (const auto& point : points) {
        low = low.cwiseMin(point);
        high = high.cwiseMax(point);
    }
    return HALF * (low + high);
}

/// From the nearest point of the segment @p from - @p to to @p point.
Eigen::Vector2d from_segment(const PlanePoint& point, const PlanePoint& from,
                             const PlanePoint& to) {
    const Eigen::Vector2d side = to - from;
    const double length2 = side.squaredNorm();
    const double fraction =
        length2 > 0.0
            ? std::clamp((point - from).dot(side) / length2, 0.0, 1.0)
            : 0.0;
    return point - from - fraction * side;
}

/// From the nearest point of a closed contour to @p point.
Eigen::Vector2d from_contour(const std::vector<PlanePoint>& contour,
                             const PlanePoint& point) {
    Eigen::Vector2d nearest = point - contour.front();
    for (std::size_t i = 0; i < contour.size(); ++i) {
        const Eigen::Vector2d residual = from_segment(
            point, contour[i], contour[(i + 1) % contour.size()]);
        if (residual.squaredNorm() < nearest.squaredNorm()) nearest = residual;
    }
    return nearest;
}

/// Normal equations of the shift that brings points onto a contour.
struct ShiftFit {
    Eigen::Matrix2d normal = Eigen::Matrix2d::Zero();
    Eigen::Vector2d gradient = Eigen::Vector2d::Zero();
    double sum2 = 0.0;

    void add(const Eigen::Vector2d& residual) {
        const double distance = residual.norm();
        if (distance == 0.0) return;
        const Eigen::Vector2d direction = residual / distance;
        normal += direction * direction.transpose();
        gradient += residual;
        sum2 += distance * distance;
    }
};

ShiftFit residuals(const std::vector<PlanePoint>& contour,
                   const std::vector<PlanePoint>& points) {
    ShiftFit fit;
    for (const auto& point : points) fit.add(from_contour(contour, point));
    return fit;
}

void move(std::vector<PlanePoint>& points, const Eigen::Vector2d& shift) {
    for (auto& point : points) point += shift;
}

}  // namespace

/// Gauss-Newton on the distances along the local normals.
double contour_departure_km(const std::vector<PlanePoint>& outline_km,
                            std::vector<PlanePoint> points) {
    if (outline_km.empty() || points.empty()) return 0.0;
    move(points, box_centre(outline_km) - box_centre(points));
    ShiftFit fit = residuals(outline_km, points);
    for (int i = 0; i < CONTOUR_FIT_ITERATIONS; ++i) {
        const Eigen::Vector2d shift =
            -fit.normal.completeOrthogonalDecomposition().solve(fit.gradient);
        move(points, shift);
        const ShiftFit next = residuals(outline_km, points);
        const bool is_settled =
            next.sum2 >= fit.sum2 * (1.0 - CONTOUR_FIT_TOLERANCE);
        fit.sum2 = std::min(fit.sum2, next.sum2);
        if (is_settled) break;
        fit = next;
    }
    return std::sqrt(fit.sum2 / static_cast<double>(points.size()));
}

}  // namespace astdyn::shape

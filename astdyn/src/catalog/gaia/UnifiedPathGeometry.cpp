#include "UnifiedPathGeometry.hpp"

#include "UnifiedCatalogConstants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace ioc::gaia::unified {

namespace {

/// A sky direction in radians.
struct SkyRad {
    double ra;
    double dec;
};

SkyRad radians_of(const CelestialPoint& point) {
    return {point.ra * DEG_TO_RAD, point.dec * DEG_TO_RAD};
}

double arc_rad(const SkyRad& from, const SkyRad& to) {
    return std::acos(std::sin(from.dec) * std::sin(to.dec) +
                     std::cos(from.dec) * std::cos(to.dec) *
                         std::cos(to.ra - from.ra));
}

double bearing_rad(const SkyRad& from, const SkyRad& to) {
    return std::atan2(
        std::sin(to.ra - from.ra) * std::cos(to.dec),
        std::cos(from.dec) * std::sin(to.dec) -
            std::sin(from.dec) * std::cos(to.dec) * std::cos(to.ra - from.ra));
}

/// The segment's ends and the point, with the point's arc from the start.
struct SegmentView {
    SkyRad start;
    SkyRad end;
    SkyRad point;
    double start_to_point_rad;
};

/// Cross-track distance when the foot falls on the segment, else the
/// distance to the nearer end.
double distance_off_segment_rad(const SegmentView& view, double length_rad) {
    double turn_rad = bearing_rad(view.start, view.point) -
                      bearing_rad(view.start, view.end);
    double cross_rad =
        std::asin(std::sin(view.start_to_point_rad) * std::sin(turn_rad));
    double along_rad =
        std::acos(std::cos(view.start_to_point_rad) / std::cos(cross_rad));
    if (along_rad > length_rad) return arc_rad(view.end, view.point);
    if (along_rad < 0 || std::cos(turn_rad) < 0)
        return view.start_to_point_rad;
    return std::abs(cross_rad);
}

double distance_to_segment_deg(const CelestialPoint& point,
                               const CelestialPoint& start,
                               const CelestialPoint& end) {
    SegmentView view{radians_of(start), radians_of(end), radians_of(point),
                     0.0};
    view.start_to_point_rad = arc_rad(view.start, view.point);
    double length_rad = arc_rad(view.start, view.end);
    if (length_rad < ZERO_SEGMENT_RAD)
        return view.start_to_point_rad / DEG_TO_RAD;
    return distance_off_segment_rad(view, length_rad) / DEG_TO_RAD;
}

}  // namespace

double distance_to_polyline_deg(const CelestialPoint& point,
                                const std::vector<CelestialPoint>& path) {
    double min_dist = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i + 1 < path.size(); ++i) {
        min_dist = std::min(
            min_dist, distance_to_segment_deg(point, path[i], path[i + 1]));
    }
    return min_dist;
}

}  // namespace ioc::gaia::unified

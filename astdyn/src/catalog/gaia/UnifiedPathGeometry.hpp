#pragma once
/// Angular distance of a sky point from a path of great-circle segments.

#include <astdyn/catalog/gaia/types.h>

#include <vector>

namespace ioc::gaia::unified {

/// Smallest distance [deg] from (ra, dec) to the segments of the path;
/// the largest double for a path of fewer than two points.
double distance_to_polyline_deg(const CelestialPoint& point,
                                const std::vector<CelestialPoint>& path);

}  // namespace ioc::gaia::unified

#include "UnifiedCorridor.hpp"

#include "UnifiedCatalogConstants.hpp"
#include "UnifiedPathGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>

namespace ioc::gaia::unified {

namespace {

struct SearchCone {
    double ra;
    double dec;
    double radius;
};

/// Cones of one radius along a path; a new cone starts where the corridor
/// leaves the last one.
class ConeCover {
public:
    ConeCover(const CorridorQueryParams& params, double radius)
        : params_(params), radius_(radius) {}

    std::vector<SearchCone> cones() {
        const auto& path = params_.path;
        cones_.clear();
        if (!path.empty()) cones_.push_back({path[0].ra, path[0].dec, radius_});
        for (std::size_t i = 0; i < path.size(); ++i) {
            cover(path[i].ra, path[i].dec);
            if (i + 1 < path.size()) cover_segment(path[i], path[i + 1]);
        }
        return cones_;
    }

private:
    void cover(double ra, double dec) {
        const SearchCone& last = cones_.back();
        double dist = angularDistance({ra, dec}, {last.ra, last.dec});
        if (dist + params_.width > last.radius)
            cones_.push_back({ra, dec, radius_});
    }

    /// Long segments get intermediate points every half radius.
    void cover_segment(const CelestialPoint& from, const CelestialPoint& to) {
        double seg_len = angularDistance({from.ra, from.dec}, {to.ra, to.dec});
        if (seg_len <= radius_) return;
        int steps = static_cast<int>(
            seg_len / (radius_ * INTERPOLATION_STEP_PER_RADIUS));
        for (int k = 1; k < steps; ++k) {
            const CelestialPoint p =
                point_between(from, to, static_cast<double>(k) / steps);
            cover(p.ra, p.dec);
        }
    }

    /// The point at the fraction @p t of the segment, along the shorter
    /// arc: a segment from 358 to 2 deg crosses 0h.
    static CelestialPoint point_between(const CelestialPoint& from,
                                        const CelestialPoint& to, double t) {
        const double delta_ra_deg =
            std::remainder(to.ra - from.ra, FULL_TURN_DEG);
        return {from.ra + t * delta_ra_deg, from.dec + t * (to.dec - from.dec)};
    }

    const CorridorQueryParams& params_;
    double radius_;
    std::vector<SearchCone> cones_;
};

std::size_t cone_cap(const CorridorQueryParams& params) {
    if (params.max_cones > 0) return params.max_cones;
    return DEFAULT_MAX_CONES;
}

/// Too many cones: the radius grows (x1.8) up to its cap, a few times.
std::vector<SearchCone> covering_cones(const CorridorQueryParams& params,
                                       double& radius) {
    radius = std::max(params.width * CONE_RADIUS_PER_WIDTH,
                      MIN_CONE_RADIUS_DEG);
    auto cones = ConeCover(params, radius).cones();
    const std::size_t max_cones = cone_cap(params);
    for (int step = 0; step < MAX_CONE_GROWTH_STEPS && cones.size() > max_cones;
         ++step) {
        if (radius >= MAX_CONE_RADIUS_DEG) break;
        radius = std::min(radius * CONE_RADIUS_GROWTH, MAX_CONE_RADIUS_DEG);
        cones = ConeCover(params, radius).cones();
    }
    return cones;
}

QueryParams cone_query(const SearchCone& cone,
                       const CorridorQueryParams& params) {
    QueryParams query;
    query.ra_center = cone.ra;
    query.dec_center = cone.dec;
    query.radius = cone.radius;
    query.max_magnitude = params.max_magnitude;
    query.min_parallax = params.min_parallax;
    return query;
}

/// Stars accepted so far, without repeats.
struct CorridorStars {
    std::vector<GaiaStar> stars;
    std::set<uint64_t> seen_source_ids;

    /// False once max_results stars are collected.
    bool add_inside(const std::vector<GaiaStar>& candidates,
                    const CorridorQueryParams& params) {
        for (const auto& star : candidates) {
            if (seen_source_ids.count(star.source_id) > 0) continue;
            double dist_deg =
                distance_to_polyline_deg({star.ra, star.dec}, params.path);
            if (!(dist_deg <= params.width)) continue;
            seen_source_ids.insert(star.source_id);
            stars.push_back(star);
            if (params.max_results > 0 && stars.size() >= params.max_results)
                return false;
        }
        return true;
    }
};

}  // namespace

std::vector<GaiaStar> stars_in_corridor(UnifiedCatalogState& state,
                                        const CorridorQueryParams& params) {
    double radius = 0.0;
    auto cones = covering_cones(params, radius);
    std::cout << "Optimized Corridor: " << params.path.size()
              << " points -> " << cones.size() << " query cones"
              << " (r=" << radius << " deg)." << std::endl;
    CorridorStars found;
    for (const auto& cone : cones) {
        if (!found.add_inside(state.cone(cone_query(cone, params)), params))
            break;
    }
    return std::move(found.stars);
}

}  // namespace ioc::gaia::unified

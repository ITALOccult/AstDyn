#include "astdyn/shape/ShapeShadow.hpp"

#include "ShapeConstants.hpp"

#include <algorithm>

namespace astdyn::shape {

namespace {

/// The silhouette at an instant and the direction it sweeps the ground.
struct Snapshot {
    ProjectedMesh mesh;
    Eigen::Vector2d along;
    double speed_km_s;

    [[nodiscard]] double duration_s(double offset_km) const {
        return chord_km(mesh, along, offset_km) / speed_km_s;
    }
};

Snapshot snapshot_at(const ShapeEvent& event, double seconds_from_ca) {
    const Eigen::Vector2d velocity =
        ground_velocity_km_s(event.params, seconds_from_ca);
    return {projected(event.body, viewpoint_at(event, seconds_from_ca)),
            velocity.normalized(), velocity.norm()};
}

BandEdges edges_of(const Snapshot& snapshot, double seconds_from_ca) {
    const LimbPoints limbs = limb_points(snapshot.mesh, snapshot.along);
    const Eigen::Vector2d left = left_of(snapshot.along);
    return {seconds_from_ca, limbs.left_km.dot(left), limbs.right_km.dot(left)};
}

physics::Distance km(double value) { return physics::Distance::from_km(value); }

}  // namespace

BandEdges edges_at(const ShapeEvent& event, double seconds_from_ca) {
    return edges_of(snapshot_at(event, seconds_from_ca), seconds_from_ca);
}

std::vector<BandEdges> edges_along_track(const ShapeEvent& event) {
    const double crossing_s = earth_crossing_s(event.params);
    std::vector<BandEdges> edges;
    for (int i = 0; i < TRACK_SAMPLES; ++i) {
        const double fraction =
            static_cast<double>(i) / (TRACK_SAMPLES - 1) - HALF;
        edges.push_back(edges_at(event, fraction * crossing_s));
    }
    return edges;
}

std::vector<DurationSample> duration_profile(const ShapeEvent& event,
                                             int line_count) {
    const Snapshot snapshot = snapshot_at(event, 0.0);
    const BandEdges edges = edges_of(snapshot, 0.0);
    std::vector<DurationSample> profile;
    for (int i = 0; i < line_count; ++i) {
        const double offset_km =
            edges.right_km + edges.width_km() * i / (line_count - 1);
        profile.push_back({offset_km, snapshot.duration_s(offset_km)});
    }
    return profile;
}

DurationSample longest_duration(const ShapeEvent& event) {
    const auto profile = duration_profile(event, DURATION_SEARCH_LINES);
    return *std::max_element(
        profile.begin(), profile.end(),
        [](const DurationSample& a, const DurationSample& b) {
            return a.duration_s < b.duration_s;
        });
}

double central_duration_s(const ShapeEvent& event) {
    return snapshot_at(event, 0.0).duration_s(0.0);
}

astrometry::ShadowLimits limits_at(const ShapeEvent& event,
                                   double seconds_from_ca) {
    const Snapshot snapshot = snapshot_at(event, seconds_from_ca);
    const LimbPoints limbs = limb_points(snapshot.mesh, snapshot.along);
    const Eigen::Vector2d left = left_of(snapshot.along);
    return {{km(limbs.left_km.x()), km(limbs.left_km.y())},
            {km(limbs.right_km.x()), km(limbs.right_km.y())},
            left};
}

}  // namespace astdyn::shape

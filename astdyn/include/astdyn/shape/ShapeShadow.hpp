#pragma once
/**
 * @file ShapeShadow.hpp
 * @brief The shadow of a real shape: band edges, durations, rotation.
 *
 * The orbit gives the centre of the shadow; the uniform-density centre of
 * the model is put there. Edges are the points of the silhouette furthest
 * from that centre on either side of the motion of the shadow over the
 * ground (Earth rotation included), so they need not be symmetric. "Left"
 * and "right" are those of somebody moving with the shadow.
 *
 * The body turns while the shadow crosses the Earth (15 degrees in 12
 * minutes with a 5 hour period): everything here is asked at an instant.
 */

#include "astdyn/astrometry/OccultationMapper.hpp"
#include "astdyn/shape/Silhouette.hpp"

#include <vector>

namespace astdyn::shape {

/// One body at one event. A view: the referenced objects must outlive it.
struct ShapeEvent {
    const SizedBody& body;
    const astrometry::OccultationParameters& params;
    astrometry::SkyDirection star;  ///< ICRS
};

/// Edges of the band, km from the centre, positive to the left.
struct BandEdges {
    double seconds_from_ca = 0.0;
    double left_km = 0.0;
    double right_km = 0.0;

    [[nodiscard]] double width_km() const { return left_km - right_km; }
};

/// Duration for an observer @c offset_km to the left of the central line.
struct DurationSample {
    double offset_km = 0.0;
    double duration_s = 0.0;
};

/// Velocity of the shadow over the ground at its centre [km/s].
[[nodiscard]] Eigen::Vector2d ground_velocity_km_s(
    const astrometry::OccultationParameters& params, double seconds_from_ca);

/// Time the centre of the shadow spends on the Earth; 0 when it misses it.
[[nodiscard]] double earth_crossing_s(
    const astrometry::OccultationParameters& params);

/// Where the body is seen from, corrected for the light time.
[[nodiscard]] Viewpoint viewpoint_at(const ShapeEvent& event,
                                     double seconds_from_ca);

[[nodiscard]] BandEdges edges_at(const ShapeEvent& event,
                                 double seconds_from_ca);

/// Edges at the closest approach and across the Earth, in time order.
[[nodiscard]] std::vector<BandEdges> edges_along_track(
    const ShapeEvent& event);

/// Durations at the closest approach on equally spaced lines, edges
/// included.
[[nodiscard]] std::vector<DurationSample> duration_profile(
    const ShapeEvent& event, int line_count);

/// The longest of the durations, and where.
[[nodiscard]] DurationSample longest_duration(const ShapeEvent& event);

/// Duration on the central line at the closest approach.
[[nodiscard]] double central_duration_s(const ShapeEvent& event);

/// Limits of the shadow for OccultationMapper::compute_path().
[[nodiscard]] astrometry::ShadowLimits limits_at(const ShapeEvent& event,
                                                 double seconds_from_ca);

}  // namespace astdyn::shape

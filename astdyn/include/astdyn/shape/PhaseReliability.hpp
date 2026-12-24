#pragma once
/**
 * @file PhaseReliability.hpp
 * @brief How far the rotation angle of a model can be trusted at an event.
 *
 * DAMIT gives no uncertainty for the period: one unit of its last digit is
 * taken, and the error of the rotation angle grows from the date of the
 * model. The silhouette stops being better than a circle when an error of
 * the angle changes it as much as a circle differs from it.
 */

#include "astdyn/shape/Silhouette.hpp"

#include <optional>

namespace astdyn::shape {

struct PhaseReliability {
    double error_deg = 0.0;      ///< estimated error of the rotation angle
    double reference_jd = 0.0;   ///< where the error starts to grow
    bool is_from_version = false;  ///< the date of the model, or its epoch
    /// Rotation that costs the silhouette its advantage on the circle; none
    /// when no rotation tried, up to 90 degrees, does (a flattened body seen
    /// from its equator).
    std::optional<double> threshold_deg;

    /// Error below half the threshold, or below half of 90 degrees without
    /// one: larger rotations were not tried.
    [[nodiscard]] bool is_reliable() const;
};

/// RMS distance [km] of @p points from the closed contour @p outline, once
/// the points are moved to where they fit it best.
[[nodiscard]] double contour_departure_km(
    const std::vector<PlanePoint>& outline_km, std::vector<PlanePoint> points);

[[nodiscard]] PhaseReliability phase_reliability(const ModelInfo& info,
                                                 const SizedBody& body,
                                                 const Viewpoint& viewpoint);

}  // namespace astdyn::shape

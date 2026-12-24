#pragma once
/// What the shape models of an asteroid say of one event (JSON "shape").

#include "astdyn/shape/PhaseReliability.hpp"
#include "astdyn/shape/ShapeModel.hpp"
#include "astdyn/shape/ShapeShadow.hpp"

#include <string>
#include <vector>

namespace astdyn::shape {

/// The shadow at the closest approach and across the Earth.
struct ShadowReport {
    BandEdges edges;
    std::vector<BandEdges> along_track;
    DurationSample longest;
    double central_duration_s = 0.0;
    std::vector<DurationSample> profile;
    std::vector<PlanePoint> outline_km;  ///< (xi, eta) from the centre
    /// Rotation of the body while its shadow crosses the Earth.
    double rotation_deg = 0.0;
};

/// One model at one event.
struct ModelReport {
    ModelInfo info;
    SpinState spin;
    /// Mean projected diameter [km] of the silhouette's body: from DAMIT for
    /// a calibrated model, the diameter of the prediction otherwise.
    double diameter_km = 0.0;
    /// Uniform-density centre (put on the orbit) from the DAMIT origin.
    double centre_offset_km = 0.0;
    ShadowReport shadow;
    PhaseReliability phase;

    /// Only a calibrated model gives the band of the prediction: in the
    /// comparison with observed occultations the others gain little on the
    /// circle.
    [[nodiscard]] bool is_primary() const { return info.is_calibrated; }
};

/// Every model of the asteroid, none chosen, beside the circle.
struct ShapeReport {
    double circle_diameter_km = 0.0;
    /// Central duration of the circle at the speed over the ground.
    double circle_duration_s = 0.0;
    std::vector<ModelReport> models;
    std::vector<std::string> notes;  ///< why models are missing or unusable
};

}  // namespace astdyn::shape

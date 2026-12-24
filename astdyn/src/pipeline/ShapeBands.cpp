#include "astdyn/pipeline/ShapeBands.hpp"

#include "ShapeBandsConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/shape/MeshGeometry.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::pipeline {

namespace {

using shape::ShapeEvent;

shape::SizedBody body_of(const shape::ShapeModel& model, double diameter_km) {
    return model.info.is_calibrated ? shape::calibrated_body(model)
                                    : shape::scaled_body(model, diameter_km);
}

shape::ShadowReport shadow_report(const ShapeEvent& event) {
    shape::ShadowReport shadow;
    shadow.edges = shape::edges_at(event, 0.0);
    shadow.along_track = shape::edges_along_track(event);
    shadow.longest = shape::longest_duration(event);
    shadow.central_duration_s = shape::central_duration_s(event);
    shadow.profile = shape::duration_profile(event, DURATION_PROFILE_LINES);
    shadow.outline_km = shape::outline(
        shape::projected(event.body, shape::viewpoint_at(event, 0.0)));
    shadow.rotation_deg = FULL_TURN_DEG *
                          shape::earth_crossing_s(event.params) /
                          constants::SECONDS_PER_HOUR /
                          event.body.spin.period_h;
    return shadow;
}

shape::ModelReport model_report(const shape::ShapeModel& model,
                                const ShapeEvent& event) {
    shape::ModelReport report{.info = model.info, .spin = model.spin};
    report.diameter_km = shape::mean_projected_diameter(event.body.mesh_km);
    const double km_per_unit =
        report.diameter_km / shape::mean_projected_diameter(model.mesh);
    report.centre_offset_km =
        km_per_unit * shape::uniform_density_centre(model.mesh).norm();
    report.shadow = shadow_report(event);
    report.phase = shape::phase_reliability(model.info, event.body,
                                            shape::viewpoint_at(event, 0.0));
    return report;
}

/// The credit the licence asks for, in the KML.
std::string credit(const shape::ModelInfo& info) {
    std::string text = "Shape model DAMIT " + info.id + ", " +
                       shape::DAMIT_URL + " (" + shape::DAMIT_LICENSE + "). " +
                       shape::DAMIT_CITATION;
    for (const auto& reference : info.references) text += "; " + reference;
    return "<![CDATA[" + text + "]]>";
}

ShadowPath shape_path(const ShapeEvent& event, double diameter_km) {
    return astrometry::OccultationMapper::compute_path(
        event.params,
        {.star = event.star,
         .asteroid_diameter = physics::Distance::from_km(diameter_km),
         .tca_utc = time::to_utc(event.params.t_ca),
         .limits_at = [&event](const time::TimeDuration& dt) {
             return shape::limits_at(event, dt.to_seconds());
         }});
}

}  // namespace

ShapeBands shape_bands(const Candidate& candidate,
                       const shape::AsteroidShapes& shapes,
                       double diameter_km) {
    ShapeBands bands;
    bands.report.notes = shapes.notes;
    bands.report.circle_diameter_km = diameter_km;
    bands.report.circle_duration_s =
        diameter_km / shape::ground_velocity_km_s(candidate.params, 0.0).norm();
    for (const auto& model : shapes.models) {
        const shape::SizedBody body = body_of(model, diameter_km);
        const ShapeEvent event{body, candidate.params,
                               {candidate.star.ra, candidate.star.dec}};
        bands.report.models.push_back(model_report(model, event));
        bands.paths.push_back(
            shape_path(event, bands.report.models.back().diameter_km));
        bands.paths.back().description = credit(model.info);
    }
    return bands;
}

}  // namespace astdyn::pipeline

#include "ShapeJSON.hpp"

#include "astdyn/shape/DamitArchive.hpp"

#include <algorithm>

namespace astdyn::io {

using json = nlohmann::json;

namespace {

json edges_json(const shape::BandEdges& edges) {
    return {{"seconds_from_ca", edges.seconds_from_ca},
            {"left_km", edges.left_km},
            {"right_km", edges.right_km},
            {"width_km", edges.width_km()}};
}

json duration_json(const shape::DurationSample& sample) {
    return {{"offset_km", sample.offset_km}, {"duration_s", sample.duration_s}};
}

template <typename Item, typename Writer>
json list_json(const std::vector<Item>& items, Writer write) {
    json list = json::array();
    for (const auto& item : items) list.push_back(write(item));
    return list;
}

json shadow_json(const shape::ShadowReport& shadow) {
    return {{"edges", edges_json(shadow.edges)},
            {"edges_along_track", list_json(shadow.along_track, edges_json)},
            {"rotation_crossing_earth_deg", shadow.rotation_deg},
            {"central_duration_s", shadow.central_duration_s},
            {"max_duration", duration_json(shadow.longest)},
            {"duration_profile", list_json(shadow.profile, duration_json)},
            {"outline_xi_eta_km",
             list_json(shadow.outline_km, [](const shape::PlanePoint& point) {
                 return json::array({point.x(), point.y()});
             })}};
}

json phase_json(const shape::PhaseReliability& phase) {
    return {{"error_deg", phase.error_deg},
            {"error_grows_from_jd", phase.reference_jd},
            {"error_grows_from",
             phase.is_from_version ? "model version" : "model epoch"},
            {"threshold_deg",
             phase.threshold_deg ? json(*phase.threshold_deg) : json(nullptr)},
            {"reliable", phase.is_reliable()}};
}

json spin_json(const shape::SpinState& spin) {
    return {{"pole_longitude_deg", spin.pole_longitude_deg},
            {"pole_latitude_deg", spin.pole_latitude_deg},
            {"period_h", spin.period_h},
            {"yorp_rad_day2", spin.yorp_rad_day2}};
}

json model_json(const shape::ModelReport& model) {
    json j{{"damit_id", model.info.id},
           {"role", model.is_primary() ? "primary" : "indicative"},
           {"calibrated", model.info.is_calibrated},
           {"version", model.info.version},
           {"quality", model.info.quality},
           {"references", model.info.references},
           {"mean_diameter_km", model.diameter_km},
           {"centre_offset_km", model.centre_offset_km},
           {"spin", spin_json(model.spin)},
           {"phase", phase_json(model.phase)},
           {"shadow", shadow_json(model.shadow)}};
    if (model.info.size.sigma_km > 0.0)
        j["diameter_sigma_km"] = model.info.size.sigma_km;
    return j;
}

/// The primary band is the silhouette when some model is calibrated.
bool has_primary(const shape::ShapeReport& report) {
    return std::any_of(
        report.models.begin(), report.models.end(),
        [](const shape::ModelReport& model) { return model.is_primary(); });
}

}  // namespace

json shape_json(const shape::ShapeReport& report) {
    return {{"source", "DAMIT"},
            {"url", shape::DAMIT_URL},
            {"license", shape::DAMIT_LICENSE},
            {"citation", shape::DAMIT_CITATION},
            {"primary_band", has_primary(report) ? "silhouette" : "circle"},
            {"circle",
             {{"diameter_km", report.circle_diameter_km},
              {"central_duration_s", report.circle_duration_s}}},
            {"models", list_json(report.models, model_json)},
            {"notes", report.notes}};
}

}  // namespace astdyn::io

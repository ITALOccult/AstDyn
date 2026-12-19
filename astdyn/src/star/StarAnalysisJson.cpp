#include "StarAnalysisJson.hpp"

namespace astdyn::star::report {
namespace {

json matrix_json(const Eigen::MatrixXd& matrix) {
    json rows = json::array();
    for (Eigen::Index i = 0; i < matrix.rows(); ++i) {
        json row = json::array();
        for (Eigen::Index j = 0; j < matrix.cols(); ++j)
            row.push_back(matrix(i, j));
        rows.push_back(row);
    }
    return rows;
}

json catalog_json(const CatalogPlace& place) {
    return {{"epoch_jyear", GAIA_DR3_EPOCH_JYEAR},
            {"ra_deg", place.ra_deg},
            {"dec_deg", place.dec_deg},
            {"parallax_mas", place.parallax_mas},
            {"pmra_mas_yr", place.pmra_mas_yr},
            {"pmdec_mas_yr", place.pmdec_mas_yr},
            {"radial_velocity_km_s",
             place.radial_velocity_km_s ? json(*place.radial_velocity_km_s)
                                        : json(nullptr)},
            {"covariance_6x6", matrix_json(place.covariance)}};
}

json propagated_json(const PropagatedPlace& place) {
    return {{"ra_deg", place.ra_deg},
            {"dec_deg", place.dec_deg},
            {"covariance_mas2", place.covariance_mas2
                                    ? matrix_json(*place.covariance_mas2)
                                    : json(nullptr)},
            {"inflation_factor", place.inflation_factor}};
}

json corrections_json(const std::vector<PositionCorrection>& corrections) {
    json rows = json::array();
    for (const auto& c : corrections)
        rows.push_back({{"name", c.name},
                        {"d_ra_cosdec_mas", c.d_ra_cosdec_mas},
                        {"d_dec_mas", c.d_dec_mas},
                        {"applied", c.is_applied},
                        {"reference", c.reference}});
    return rows;
}

json position_json(const StarPosition& position) {
    return {{"catalog", catalog_json(position.catalog)},
            {"propagated", propagated_json(position.propagated)},
            {"corrections", corrections_json(position.corrections)},
            {"final", {{"ra_deg", position.final_place.ra_deg},
                       {"dec_deg", position.final_place.dec_deg}}}};
}

json comparisons_json(const std::vector<CatalogComparison>& comparisons) {
    json rows = json::array();
    for (const auto& c : comparisons)
        rows.push_back({{"catalogue", c.name},
                        {"d_ra_cosdec_mas", c.d_ra_cosdec_mas},
                        {"d_dec_mas", c.d_dec_mas},
                        {"sigma_mas", c.sigma_mas}});
    return rows;
}

json projection_json(const std::optional<EventProjection>& projection) {
    if (!projection) return nullptr;
    return {{"distance_au", projection->distance_au},
            {"diameter_km", projection->diameter_km},
            {"diameter_error_km", projection->diameter_error_km},
            {"position_sigma_km", projection->position_sigma_km}};
}

}  // namespace

json options_json(const StarAnalysisOptions& options) {
    return {{"rotation_correction", options.rotation_correction},
            {"light_deflection", name_of(options.light_deflection)},
            {"gaia_error_inflation", options.gaia_error_inflation},
            {"inflate_unreliable", options.inflate_unreliable},
            {"diameter_source", name_of(options.diameter_source)},
            {"catalog_comparison", options.catalog_comparison}};
}

json analysis_json(const StarAnalysis& analysis) {
    const auto& id = analysis.identity;
    return {{"identity", {{"source_id", id.source_id},
                          {"hipparcos", id.hipparcos},
                          {"tycho2", id.tycho2},
                          {"origin", id.origin}}},
            {"epoch_jd_tdb", analysis.epoch_jd_tdb},
            {"position", position_json(analysis.position)},
            {"diameter", {{"value_mas", analysis.diameter.value_mas},
                          {"error_mas", analysis.diameter.error_mas},
                          {"method", analysis.diameter.method}}},
            {"quality", {{"verdict", name_of(analysis.quality.verdict)},
                         {"reasons", analysis.quality.reasons}}},
            {"comparisons", comparisons_json(analysis.comparisons)},
            {"projection", projection_json(analysis.projection)}};
}

}  // namespace astdyn::star::report

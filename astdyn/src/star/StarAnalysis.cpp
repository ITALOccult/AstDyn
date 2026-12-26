#include "astdyn/star/StarAnalysis.hpp"

#include "StarAnalysisParts.hpp"

#include <stdexcept>

namespace astdyn::star {
namespace {

StarIdentity identity_of(const StarRecord& record) {
    const auto& star = record.star;
    return {star.source_id, star.hip_designation, star.tycho2_designation,
            record.origin};
}

CatalogPlace catalog_place(const catalog::Star& star) {
    return {star.ra.to_deg(),
            star.dec.to_deg(),
            star.parallax.to_mas(),
            star.pm_ra_cosdec.to_mas_yr(),
            star.pm_dec.to_mas_yr(),
            star.details.radial_velocity_km_s,
            catalog_covariance(star)};
}

/// The star, when and how it is analysed.
struct StarAtEpoch {
    const catalog::Star& star;
    const StarAnalysisOptions& options;
    const AnalysisEpoch& epoch;
};

/// Without the Earth there is no correction: the place is barycentric.
StarPosition position_of(const StarAtEpoch& request,
                         const std::optional<ObserverGeometry>& geometry) {
    StarPosition position{catalog_place(request.star),
                          parts::propagated_place(request.star, request.epoch,
                                                  geometry, request.options),
                          {},
                          {}};
    const auto& propagated = position.propagated;
    position.final_place = {propagated.ra_deg, propagated.dec_deg};
    if (!geometry) return position;
    const auto sky = astrometry::SkyCoord<core::GCRF>::from_deg(
        propagated.ra_deg, propagated.dec_deg);
    const parts::CorrectionContext context{request.star, request.epoch,
                                           *geometry, request.options};
    position.corrections = parts::correction_rows(sky, context);
    position.final_place = parts::corrected(sky, context, request.options);
    return position;
}

std::vector<CatalogComparison> comparisons_of(
    const catalog::Star& star, const AnalysisEpoch& epoch,
    const std::vector<ReferenceStar>& references) {
    if (references.empty()) return {};
    const double years = parts::years_since_gaia_epoch(epoch.t);
    return parts::catalogue_differences(
        references, parts::place_of(star.predict_at(epoch.t)),
        GAIA_DR3_EPOCH_JYEAR + years);
}

}  // namespace

StarAnalysisOptions options_at(const StarAnalysisOptions& options,
                               const AnalysisEpoch& epoch) {
    if (epoch.asteroid_distance_au > 0.0) return options;
    if (options.light_deflection == LightDeflectionModel::differential)
        throw std::invalid_argument(
            "star.light_deflection differential needs the asteroid's "
            "distance (--asteroid-distance)");
    StarAnalysisOptions used = options;
    if (used.light_deflection == LightDeflectionModel::occult)
        used.light_deflection = LightDeflectionModel::star;
    return used;
}

StarAnalysis analyze(const StarRecord& record,
                     const StarAnalysisOptions& requested_options,
                     const AnalysisEpoch& epoch,
                     const StarDataProvider& provider) {
    const auto options = options_at(requested_options, epoch);
    const catalog::Star star = provider.with_formal_errors(record.star);
    StarAnalysis analysis;
    analysis.identity = identity_of(record);
    analysis.epoch_jd_tdb = epoch.t.jd();
    analysis.position =
        position_of({star, options, epoch}, provider.geometry(epoch.t));
    analysis.diameter = star_diameter(star, options.diameter_source);
    analysis.quality = star_quality(star);
    if (options.catalog_comparison)
        analysis.comparisons =
            comparisons_of(star, epoch, provider.reference_stars(star));
    analysis.projection =
        parts::projection_at(analysis, epoch.asteroid_distance_au);
    return analysis;
}

}  // namespace astdyn::star

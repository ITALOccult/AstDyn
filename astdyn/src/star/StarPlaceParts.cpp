#include "StarAnalysisParts.hpp"

#include "astdyn/astrometry/StarDiameter.hpp"
#include "astdyn/star/StarAnalysisConstants.hpp"
#include "astdyn/star/StarCovariance.hpp"

#include <cmath>

namespace astdyn::star::parts {
namespace {

std::optional<Eigen::Matrix2d> in_mas2(
    const std::optional<Eigen::Matrix2d>& covariance_rad2) {
    if (!covariance_rad2) return std::nullopt;
    return *covariance_rad2 * (MAS_PER_RAD * MAS_PER_RAD);
}

double inflation_of(const catalog::Star& star,
                    const StarAnalysisOptions& options) {
    if (!is_error_inflated(star, options)) return 1.0;
    return gaia_error_inflation_factor(star.g_mag);
}

SkyPlace propagated_linearly(const ReferenceStar& reference,
                             double epoch_jyear) {
    const double years = epoch_jyear - reference.epoch_jyear;
    const double cos_dec = std::cos(reference.dec_deg * constants::DEG_TO_RAD);
    return {reference.ra_deg +
                reference.motion.pmra_mas_yr * years / cos_dec / MAS_PER_DEG,
            reference.dec_deg +
                reference.motion.pmdec_mas_yr * years / MAS_PER_DEG};
}

double sigma_at(const ReferenceStar& reference, double epoch_jyear) {
    const double motion_mas =
        reference.motion.sigma_mas_yr * (epoch_jyear - reference.epoch_jyear);
    return std::hypot(reference.sigma_mas, motion_mas);
}

double semi_major_mas(const Eigen::Matrix2d& covariance_mas2) {
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> solver(covariance_mas2);
    return std::sqrt(std::max(solver.eigenvalues().maxCoeff(), 0.0));
}

}  // namespace

PropagatedPlace propagated_place(
    const catalog::Star& star, const AnalysisEpoch& epoch,
    const std::optional<ObserverGeometry>& geometry,
    const StarAnalysisOptions& options) {
    std::optional<Eigen::Vector3d> earth_m;
    if (geometry) earth_m = geometry->earth_ssb_m;
    const auto place = place_of(star.predict_at(epoch.t, earth_m));
    const auto gaia = gaia_place_covariance(
        star, years_since_gaia_epoch(epoch.t));
    return {place.ra_deg, place.dec_deg,
            in_mas2(prediction_star_covariance(gaia, star, options)),
            inflation_of(star, options)};
}

std::vector<CatalogComparison> catalogue_differences(
    const std::vector<ReferenceStar>& references, const SkyPlace& gaia,
    double epoch_jyear) {
    std::vector<CatalogComparison> differences;
    for (const auto& reference : references) {
        const auto d = offset_mas(
            gaia, propagated_linearly(reference, epoch_jyear));
        differences.push_back({reference.name, d.x(), d.y(),
                               sigma_at(reference, epoch_jyear)});
    }
    return differences;
}

std::optional<EventProjection> projection_at(const StarAnalysis& analysis,
                                             double distance_au) {
    if (distance_au <= 0.0) return std::nullopt;
    const auto& covariance = analysis.position.propagated.covariance_mas2;
    const double sigma_mas = covariance ? semi_major_mas(*covariance) : 0.0;
    const auto km = [distance_au](double mas) {
        return astrometry::shadow_width_km(0.0, mas, distance_au);
    };
    return EventProjection{distance_au, km(analysis.diameter.value_mas),
                           km(analysis.diameter.error_mas), km(sigma_mas)};
}

}  // namespace astdyn::star::parts

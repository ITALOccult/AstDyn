#include "astdyn/star/StarCovariance.hpp"

#include "astdyn/astrometry/StellarCovariance.hpp"
#include "astdyn/star/StarQuality.hpp"

namespace astdyn::star {
namespace {

using FiveErrors = Eigen::Matrix<double, ASTROMETRIC_PARAMETERS, 1>;

/// All ten correlations, not a diagonal approximation: Gaia publishes them
/// because the ellipse is wrong without them.
astrometry::GaiaCorrelations correlations_of(const catalog::Star& star) {
    astrometry::GaiaCorrelations gc;
    gc.ra_dec = star.ra_dec_corr;
    gc.ra_parallax = star.ra_parallax_corr;
    gc.ra_pmra = star.ra_pmra_corr;
    gc.ra_pmdec = star.ra_pmdec_corr;
    gc.dec_parallax = star.dec_parallax_corr;
    gc.dec_pmra = star.dec_pmra_corr;
    gc.dec_pmdec = star.dec_pmdec_corr;
    gc.parallax_pmra = star.parallax_pmra_corr;
    gc.parallax_pmdec = star.parallax_pmdec_corr;
    gc.pmra_pmdec = star.pmra_pmdec_corr;
    return gc;
}

FiveErrors five_errors(const catalog::Star& star) {
    FiveErrors errors;
    errors << star.ra_error_mas, star.dec_error_mas, star.parallax_error_mas,
        star.pmra_error_mas_yr, star.pmdec_error_mas_yr;
    return errors;
}

bool has_full_solution(const catalog::Star& star) {
    return star.astrometric_params_solved >= FULL_SOLUTION_PARAMETERS;
}

/// The two catalogue position variances, rad^2.
Eigen::Matrix2d position_only_covariance(const catalog::Star& star) {
    const double ra_rad = star.ra_error_mas / MAS_PER_RAD;
    const double dec_rad = star.dec_error_mas / MAS_PER_RAD;
    return Eigen::Vector2d(ra_rad * ra_rad, dec_rad * dec_rad).asDiagonal();
}

}  // namespace

CatalogCovariance catalog_covariance(const catalog::Star& star) {
    CatalogCovariance covariance = CatalogCovariance::Zero();
    if (has_full_solution(star))
        covariance.topLeftCorner<ASTROMETRIC_PARAMETERS,
                                 ASTROMETRIC_PARAMETERS>() =
            astrometry::build_c5(five_errors(star), correlations_of(star));
    else
        covariance.topLeftCorner<2, 2>() =
            position_only_covariance(star) * MAS_PER_RAD * MAS_PER_RAD;
    const double rv_error =
        star.details.radial_velocity_error_km_s.value_or(0.0);
    covariance(RADIAL_VELOCITY_INDEX, RADIAL_VELOCITY_INDEX) =
        rv_error * rv_error;
    return covariance;
}

std::optional<Eigen::Matrix2d> gaia_place_covariance(
    const catalog::Star& star, double years_since_2016) {
    if (!has_full_solution(star)) return std::nullopt;
    return astrometry::stellar_covariance(
        astrometry::build_c5(five_errors(star), correlations_of(star)),
        years_since_2016);
}

std::optional<Eigen::Matrix2d> prediction_star_covariance(
    const std::optional<Eigen::Matrix2d>& gaia, const catalog::Star& star,
    const StarAnalysisOptions& options) {
    if (!is_error_inflated(star, options)) return gaia;
    const double factor = gaia_error_inflation_factor(star.g_mag);
    if (gaia) return *gaia * (factor * factor);
    if (star.ra_error_mas <= 0.0) return std::nullopt;
    return position_only_covariance(star) * (factor * factor);
}

}  // namespace astdyn::star

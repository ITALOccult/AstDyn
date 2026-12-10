#include "OccultationStarErrors.hpp"

#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/astrometry/StellarCovariance.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"

namespace astdyn::astrometry::occultation {

namespace {

void copy_errors(catalog::Star& star, const catalog::StarAstrometricErrors& e) {
    star.ra_error_mas = e.ra_error_mas;
    star.dec_error_mas = e.dec_error_mas;
    star.parallax_error_mas = e.parallax_error_mas;
    star.pmra_error_mas_yr = e.pmra_error_mas_yr;
    star.pmdec_error_mas_yr = e.pmdec_error_mas_yr;
    star.astrometric_params_solved = e.astrometric_params_solved;
}

void copy_correlations(catalog::Star& star,
                       const catalog::StarAstrometricErrors& e) {
    star.ra_dec_corr = e.ra_dec_corr;
    star.ra_parallax_corr = e.ra_parallax_corr;
    star.ra_pmra_corr = e.ra_pmra_corr;
    star.ra_pmdec_corr = e.ra_pmdec_corr;
    star.dec_parallax_corr = e.dec_parallax_corr;
    star.dec_pmra_corr = e.dec_pmra_corr;
    star.dec_pmdec_corr = e.dec_pmdec_corr;
    star.parallax_pmra_corr = e.parallax_pmra_corr;
    star.parallax_pmdec_corr = e.parallax_pmdec_corr;
    star.pmra_pmdec_corr = e.pmra_pmdec_corr;
}

/// The star with its formal errors, fetched when the catalogue has none.
catalog::Star with_formal_errors(const catalog::Star& star) {
    catalog::Star enriched = star;
    if (enriched.ra_error_mas == 0.0 && enriched.pmra_error_mas_yr == 0.0) {
        if (auto e =
                catalog::GaiaDR3Catalog::instance().fetch_astrometric_errors(
                    enriched.source_id)) {
            copy_errors(enriched, *e);
            copy_correlations(enriched, *e);
        }
    }
    return enriched;
}

/// All ten correlations, not a diagonal approximation: Gaia publishes them
/// because the ellipse is wrong without them.
GaiaCorrelations correlations_of(const catalog::Star& star) {
    GaiaCorrelations gc;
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

/// Julian year of `t` against Gaia's 2016.0 reference epoch. Not a detail:
/// ten years of proper-motion uncertainty typically dwarf the catalogue
/// position error.
double years_from_gaia_epoch(time::EpochTDB t) {
    return dt_from_epoch(J2000_JULIAN_YEAR + (t.mjd() - constants::MJD2000) /
                                                 constants::DAYS_PER_YEAR);
}

}  // namespace

std::optional<Eigen::Matrix2d> star_covariance(const catalog::Star& star,
                                               time::EpochTDB t) {
    const catalog::Star enriched = with_formal_errors(star);
    // Position, parallax and proper motion are all needed.
    if (enriched.astrometric_params_solved < ASTROMETRIC_PARAMETERS)
        return std::nullopt;
    Eigen::Matrix<double, ASTROMETRIC_PARAMETERS, 1> serr;
    serr << enriched.ra_error_mas, enriched.dec_error_mas,
        enriched.parallax_error_mas, enriched.pmra_error_mas_yr,
        enriched.pmdec_error_mas_yr;
    return stellar_covariance(build_c5(serr, correlations_of(enriched)),
                              years_from_gaia_epoch(t));
}

}  // namespace astdyn::astrometry::occultation

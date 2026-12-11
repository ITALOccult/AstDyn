#include "GaiaStarConversion.hpp"

namespace astdyn::catalog::gaia_dr3 {

namespace {

void copy_correlations(StarAstrometricErrors& e, const Star& s) {
    e.ra_dec_corr = s.ra_dec_corr;
    e.ra_parallax_corr = s.ra_parallax_corr;
    e.ra_pmra_corr = s.ra_pmra_corr;
    e.ra_pmdec_corr = s.ra_pmdec_corr;
    e.dec_parallax_corr = s.dec_parallax_corr;
    e.dec_pmra_corr = s.dec_pmra_corr;
    e.dec_pmdec_corr = s.dec_pmdec_corr;
    e.parallax_pmra_corr = s.parallax_pmra_corr;
    e.parallax_pmdec_corr = s.parallax_pmdec_corr;
    e.pmra_pmdec_corr = s.pmra_pmdec_corr;
}

}  // namespace

StarAstrometricErrors errors_of(const Star& s) {
    StarAstrometricErrors e;
    e.ra_error_mas = s.ra_error_mas;
    e.dec_error_mas = s.dec_error_mas;
    e.parallax_error_mas = s.parallax_error_mas;
    e.pmra_error_mas_yr = s.pmra_error_mas_yr;
    e.pmdec_error_mas_yr = s.pmdec_error_mas_yr;
    e.astrometric_params_solved = s.astrometric_params_solved;
    copy_correlations(e, s);
    return e;
}

}  // namespace astdyn::catalog::gaia_dr3

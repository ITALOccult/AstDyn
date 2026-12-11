#include "GaiaStarConversion.hpp"

namespace astdyn::catalog::gaia_dr3 {

namespace {

using ioc::gaia::GaiaStar;

void copy_designations(Star& out, const GaiaStar& s) {
    out.source_id = static_cast<int64_t>(s.source_id);
    out.common_name = s.common_name;
    out.hd_designation = s.hd_designation;
    out.hip_designation = s.hip_designation;
    out.tycho2_designation = s.tycho2_designation;
    out.sao_designation = s.sao_designation;
}

void copy_astrometry(Star& out, const GaiaStar& s) {
    out.ra = RightAscension(Angle::from_deg(s.ra));
    out.dec = Declination(Angle::from_deg(s.dec));
    out.parallax = Parallax::from_mas(s.parallax);
    out.parallax_error_mas = s.parallax_error;
    out.pm_ra_cosdec = ProperMotion::from_mas_yr(s.pmra);
    out.pm_dec = ProperMotion::from_mas_yr(s.pmdec);
    out.pmra_error_mas_yr = s.pmra_error;
    out.pmdec_error_mas_yr = s.pmdec_error;
}

/// ra_error is alpha* (Gaia convention); the correlations are meaningful
/// only when astrometric_params_solved >= 5.
void copy_error_model(Star& out, const GaiaStar& s) {
    out.ra_error_mas = s.ra_error;
    out.dec_error_mas = s.dec_error;
    out.astrometric_params_solved = s.astrometric_params_solved;
    out.ra_dec_corr = s.ra_dec_corr;
    out.ra_parallax_corr = s.ra_parallax_corr;
    out.ra_pmra_corr = s.ra_pmra_corr;
    out.ra_pmdec_corr = s.ra_pmdec_corr;
    out.dec_parallax_corr = s.dec_parallax_corr;
    out.dec_pmra_corr = s.dec_pmra_corr;
    out.dec_pmdec_corr = s.dec_pmdec_corr;
    out.parallax_pmra_corr = s.parallax_pmra_corr;
    out.parallax_pmdec_corr = s.parallax_pmdec_corr;
    out.pmra_pmdec_corr = s.pmra_pmdec_corr;
}

void copy_photometry(Star& out, const GaiaStar& s) {
    out.g_mag = s.phot_g_mean_mag;
    out.bp_mag = s.phot_bp_mean_mag;
    out.rp_mag = s.phot_rp_mean_mag;
    out.bp_rp = s.bp_rp;
    out.ruwe = s.ruwe;
    out.astrometric_excess_noise = s.astrometric_excess_noise;
}

ioc::gaia::ChebyshevPolynomial to_gaia(const ChebyshevSegment& segment) {
    ioc::gaia::ChebyshevPolynomial poly;
    poly.t_start = segment.t_start;
    poly.t_end = segment.t_end;
    poly.coeffs_ra = segment.ra_coeffs;
    poly.coeffs_dec = segment.dec_coeffs;
    return poly;
}

}  // namespace

Star star_from_gaia(const GaiaStar& gaia) {
    Star out;
    copy_designations(out, gaia);
    copy_astrometry(out, gaia);
    copy_error_model(out, gaia);
    copy_photometry(out, gaia);
    return out;
}

std::vector<Star> stars_from_gaia(const std::vector<GaiaStar>& gaia) {
    std::vector<Star> out;
    out.reserve(gaia.size());
    for (const auto& star : gaia) out.push_back(star_from_gaia(star));
    return out;
}

ioc::gaia::QueryParams to_gaia(const ConeQuery& q) {
    ioc::gaia::QueryParams p;
    p.ra_center = q.ra.to_deg();
    p.dec_center = q.dec.to_deg();
    p.radius = q.radius.to_deg();
    p.max_magnitude = q.max_magnitude;
    p.min_parallax = q.min_parallax.to_mas();
    return p;
}

ioc::gaia::CorridorQueryParams to_gaia(const CorridorQuery& q) {
    ioc::gaia::CorridorQueryParams p;
    p.path = corridor_path(q);
    p.width = q.width.to_deg();
    p.max_magnitude = q.max_magnitude;
    p.min_parallax = q.min_parallax.to_mas();
    p.max_results = q.max_results;
    return p;
}

ioc::gaia::OrbitQueryParams to_gaia(const OrbitQuery& q) {
    ioc::gaia::OrbitQueryParams p;
    p.t_start = q.t_start.jd();
    p.t_end = q.t_end.jd();
    p.width = q.width.to_deg();
    p.max_magnitude = q.max_magnitude;
    p.step_size = q.step_days;
    for (const auto& segment : q.segments)
        p.polynomials.push_back(to_gaia(segment));
    return p;
}

std::vector<ioc::gaia::CelestialPoint> corridor_path(const CorridorQuery& q) {
    std::vector<ioc::gaia::CelestialPoint> path;
    for (const auto& point : q.path)
        path.emplace_back(point.ra().to_deg(), point.dec().to_deg());
    return path;
}

}  // namespace astdyn::catalog::gaia_dr3

/**
 * @file ResidualScores.cpp
 * @brief O-C, weights and statistics of the residuals.
 */

#include "ResidualScores.hpp"

#include <algorithm>
#include <cmath>

#include "ResidualsConstants.hpp"

namespace astdyn::orbit_determination {

using namespace residuals_constants;

namespace {

double positive_sigma(double sigma_rad) {
    return sigma_rad <= 0.0 ? MIN_SIGMA_RAD : sigma_rad;
}

// The RA residual is projected with the COMPUTED dec, consistent with the
// design matrix partial d(RA*cos(dec))/dx evaluated at the computed place.
void fill_offsets(ObservationResidual& result,
                  const observations::OpticalObservation& obs) {
    astrometry::Angle d_ra = obs.ra - result.computed_ra;
    d_ra = d_ra.wrap_pi();
    result.residual_ra = d_ra * std::cos(result.computed_dec.to_rad());
    result.residual_dec = obs.dec - result.computed_dec;
}

// The RA sigma is projected too, so that chi² = (d_ra cos dec)² /
// (sigma_ra cos dec)² = d_ra² / sigma_ra² (the unprojected contribution).
void fill_weights(ObservationResidual& result,
                  const observations::OpticalObservation& obs) {
    const double cos_comp_dec = std::cos(result.computed_dec.to_rad());
    double sig_ra_rad = positive_sigma(obs.sigma_ra.to_rad());
    double sig_dec_rad = positive_sigma(obs.sigma_dec.to_rad());
    const double sig_ra_proj = sig_ra_rad * std::max(cos_comp_dec, MIN_COS_DEC);
    result.weight_ra = 1.0 / (sig_ra_proj * sig_ra_proj);
    result.weight_dec = 1.0 / (sig_dec_rad * sig_dec_rad);
    result.normalized_ra = result.residual_ra.to_rad() / sig_ra_proj;
    result.normalized_dec = result.residual_dec.to_rad() / sig_dec_rad;
}

void apply_whitening(ObservationResidual& result,
                     const observations::OpticalObservation& obs) {
    const auto whitening = whitening_matrix(obs);
    if (!whitening) return;
    const Eigen::Vector2d z =
        *whitening * Eigen::Vector2d(result.residual_ra.to_rad(),
                                     result.residual_dec.to_rad());
    result.normalized_ra = z.x();
    result.normalized_dec = z.y();
}

}  // namespace

ObservationResidual residual_of(const observations::OpticalObservation& obs,
                                const Topocentric& topocentric,
                                const ApparentPlace& place) {
    ObservationResidual result;
    result.time = obs.time;
    result.observatory_code = obs.observatory_code;
    result.outlier = false;
    result.range = physics::Distance::from_si(topocentric.range_m);
    result.range_rate = physics::Velocity::from_si(topocentric.range_rate_ms);
    result.computed_ra = place.ra;
    result.computed_dec = place.dec;
    fill_offsets(result, obs);
    fill_weights(result, obs);
    apply_whitening(result, obs);
    result.chi_squared = result.normalized_ra * result.normalized_ra +
                         result.normalized_dec * result.normalized_dec;
    return result;
}

ResidualSums accumulated_residuals(
    const std::vector<ObservationResidual>& residuals,
    ResidualStatistics& stats) {
    ResidualSums sums;
    for (const auto& res : residuals) {
        if (res.outlier) {
            stats.num_outliers++;
            continue;
        }
        sums.accepted_count++;
        double res_ra_rad = res.residual_ra.to_rad();
        double res_dec_rad = res.residual_dec.to_rad();
        sums.sum_sq_ra += res_ra_rad * res_ra_rad;
        sums.sum_sq_dec += res_dec_rad * res_dec_rad;
        sums.chi_squared += res.chi_squared;
        stats.max_abs_ra = astrometry::Angle::from_rad(
            std::max(stats.max_abs_ra.to_rad(), std::abs(res_ra_rad)));
        stats.max_abs_dec = astrometry::Angle::from_rad(
            std::max(stats.max_abs_dec.to_rad(), std::abs(res_dec_rad)));
    }
    return sums;
}

void fill_rms(ResidualStatistics& stats, const ResidualSums& sums,
              int num_parameters) {
    const int accepted_count = sums.accepted_count;
    stats.rms_ra =
        astrometry::Angle::from_rad(std::sqrt(sums.sum_sq_ra / accepted_count));
    stats.rms_dec = astrometry::Angle::from_rad(
        std::sqrt(sums.sum_sq_dec / accepted_count));
    stats.rms_total = astrometry::Angle::from_rad(
        std::sqrt((sums.sum_sq_ra + sums.sum_sq_dec) / (2.0 * accepted_count)));
    stats.chi_squared = sums.chi_squared;
    stats.degrees_of_freedom = 2 * accepted_count - num_parameters;
    stats.reduced_chi_squared = 0.0;
    stats.weighted_rms = 0.0;
    if (stats.degrees_of_freedom <= 0) return;
    stats.reduced_chi_squared = sums.chi_squared / stats.degrees_of_freedom;
    stats.weighted_rms = std::sqrt(stats.reduced_chi_squared);
}

void clear_rms(ResidualStatistics& stats) {
    stats.rms_ra = astrometry::Angle::zero();
    stats.rms_dec = astrometry::Angle::zero();
    stats.rms_total = astrometry::Angle::zero();
    stats.chi_squared = 0.0;
    stats.degrees_of_freedom = 0;
    stats.reduced_chi_squared = 0.0;
    stats.weighted_rms = 0.0;
}

}  // namespace astdyn::orbit_determination

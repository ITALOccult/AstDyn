/**
 * @file LeastSquaresStatistics.cpp
 * @brief RMS, outlier marking and fit statistics of the least-squares
 *        fitter.
 */

#include "LeastSquaresStatistics.hpp"

#include <cmath>

namespace astdyn::orbit_determination {

namespace {

double squared_norm_arcsec(const ObservationResidual& res) {
    return res.residual_ra.to_arcsec() * res.residual_ra.to_arcsec() +
           res.residual_dec.to_arcsec() * res.residual_dec.to_arcsec();
}

}  // namespace

std::optional<double> component_rms_arcsec(
    const std::vector<ObservationResidual>& residuals) {
    double sum_sq = 0.0;
    int count = 0;
    for (const auto& res : residuals) {
        if (res.outlier) continue;
        sum_sq += res.residual_ra.to_arcsec() * res.residual_ra.to_arcsec();
        sum_sq += res.residual_dec.to_arcsec() * res.residual_dec.to_arcsec();
        count += 2;
    }
    if (count == 0) return std::nullopt;
    return std::sqrt(sum_sq / count);
}

double observation_rms_arcsec(
    const std::vector<ObservationResidual>& residuals) {
    double sum = 0.0;
    int count = 0;
    for (const auto& r : residuals) {
        if (r.outlier) continue;
        sum += std::pow(r.residual_ra.to_arcsec(), 2) +
               std::pow(r.residual_dec.to_arcsec(), 2);
        count += 2;
    }
    return (count > 0) ? std::sqrt(sum / count) : 0.0;
}

int mark_outliers(std::vector<ObservationResidual>& residuals,
                  double threshold_arcsec) {
    int num_rejected = 0;
    for (auto& res : residuals) {
        if (res.outlier) continue;
        if (std::sqrt(squared_norm_arcsec(res)) > threshold_arcsec) {
            res.outlier = true;
            num_rejected++;
        }
    }
    return num_rejected;
}

ArcsecSums arcsec_sums(const std::vector<ObservationResidual>& residuals) {
    ArcsecSums sums;
    for (const auto& res : residuals) {
        if (res.outlier) continue;
        sums.sum_ra_sq +=
            res.residual_ra.to_arcsec() * res.residual_ra.to_arcsec();
        sums.sum_dec_sq +=
            res.residual_dec.to_arcsec() * res.residual_dec.to_arcsec();
        // Chi-squared is sum of normalized residuals squared
        sums.chi_squared += res.chi_squared;
        sums.count++;
    }
    return sums;
}

void fill_fit_rms(FitResult& result, const ArcsecSums& sums) {
    const int count = sums.count;
    result.rms_ra =
        astrometry::Angle::from_arcsec(std::sqrt(sums.sum_ra_sq / count));
    result.rms_dec =
        astrometry::Angle::from_arcsec(std::sqrt(sums.sum_dec_sq / count));
    result.rms_total = astrometry::Angle::from_arcsec(
        std::sqrt((sums.sum_ra_sq + sums.sum_dec_sq) / (2 * count)));
    // Reduced chi-squared
    if (2 * count > STATE_SIZE) result.chi_squared /= (2 * count - STATE_SIZE);
}

void clear_fit_rms(FitResult& result) {
    result.rms_ra = astrometry::Angle::from_arcsec(0.0);
    result.rms_dec = astrometry::Angle::from_arcsec(0.0);
    result.rms_total = astrometry::Angle::from_arcsec(0.0);
    result.chi_squared = 0.0;
}

}  // namespace astdyn::orbit_determination

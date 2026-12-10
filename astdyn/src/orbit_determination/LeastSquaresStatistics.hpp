/**
 * @file LeastSquaresStatistics.hpp
 * @brief RMS, outlier marking and fit statistics of the least-squares
 *        fitter (internal).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_STATISTICS_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_STATISTICS_HPP

#include <optional>

#include "astdyn/orbit_determination/LeastSquaresFitter.hpp"

namespace astdyn::orbit_determination {

/// Sums over the accepted residuals [arcsec²].
struct ArcsecSums {
    double sum_ra_sq = 0.0;
    double sum_dec_sq = 0.0;
    double chi_squared = 0.0;
    int count = 0;
};

/**
 * @brief RMS [arcsec] of the accepted residuals, adding RA² and Dec² one at
 *        a time (the outlier-rejection order); nullopt if none.
 */
std::optional<double> component_rms_arcsec(
    const std::vector<ObservationResidual>& residuals);

/**
 * @brief RMS [arcsec] of the accepted residuals, adding RA² + Dec² per
 *        observation (the line-search order); 0 if none.
 */
double observation_rms_arcsec(
    const std::vector<ObservationResidual>& residuals);

/** @brief Marks the residuals beyond the threshold [arcsec]; their count. */
int mark_outliers(std::vector<ObservationResidual>& residuals,
                  double threshold_arcsec);

/** @brief Sums of the accepted residuals. */
ArcsecSums arcsec_sums(const std::vector<ObservationResidual>& residuals);

/** @brief RMS and reduced chi² from the sums (count > 0). */
void fill_fit_rms(FitResult& result, const ArcsecSums& sums);

/** @brief Statistics of a fit with no accepted residual. */
void clear_fit_rms(FitResult& result);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_STATISTICS_HPP

/**
 * @file ResidualScores.hpp
 * @brief O-C, weights and statistics of the residuals (internal).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_SCORES_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_SCORES_HPP

#include "ResidualGeometry.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination {

/// Sums over the accepted (non-outlier) residuals.
struct ResidualSums {
    double sum_sq_ra = 0.0;
    double sum_sq_dec = 0.0;
    double chi_squared = 0.0;
    int accepted_count = 0;
};

/**
 * @brief O-C residual, weights, normalized residuals and chi² of one
 *        observation against its computed place.
 */
ObservationResidual residual_of(const observations::OpticalObservation& obs,
                                const Topocentric& topocentric,
                                const ApparentPlace& place);

/**
 * @brief Sums of the accepted residuals; counts the outliers and the
 *        maximum |residuals| into stats.
 */
ResidualSums accumulated_residuals(
    const std::vector<ObservationResidual>& residuals,
    ResidualStatistics& stats);

/** @brief RMS, chi² and degrees of freedom from the sums. */
void fill_rms(ResidualStatistics& stats, const ResidualSums& sums,
              int num_parameters);

/** @brief Statistics of an empty set: all zero. */
void clear_rms(ResidualStatistics& stats);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_RESIDUAL_SCORES_HPP

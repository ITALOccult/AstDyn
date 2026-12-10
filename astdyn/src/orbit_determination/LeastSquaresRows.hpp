/**
 * @file LeastSquaresRows.hpp
 * @brief Design-matrix rows, weighted residual vectors and state updates of
 *        the least-squares fitter (internal).
 */
#ifndef ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_ROWS_HPP
#define ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_ROWS_HPP

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination {

/// Rows (RA·cos dec, Dec) of the design matrix of one observation.
using DesignRows = Eigen::Matrix<double, 2, STATE_SIZE>;

/// Residuals [rad] and weights [1/rad²], two entries per observation;
/// zero for outliers.
struct WeightedResiduals {
    Eigen::VectorXd values;
    Eigen::VectorXd weights;
};

/**
 * @brief A_i = H_i × Φ_SI: topocentric partials of the residual mapped to
 *        the initial epoch through the STM.
 */
DesignRows observation_rows(const ObservationResidual& res,
                            const astdyn::Matrix6d& stm);

/** @brief Residual and weight vectors of the normal equations. */
WeightedResiduals weighted_residuals(
    const std::vector<ObservationResidual>& residuals);

/** @brief State shifted by a correction [m, m/s]; same epoch and GM. */
physics::CartesianStateTyped<core::GCRF> shifted_state(
    const physics::CartesianStateTyped<core::GCRF>& state,
    const Eigen::Vector<double, STATE_SIZE>& step);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_SRC_ORBIT_DETERMINATION_LEAST_SQUARES_ROWS_HPP

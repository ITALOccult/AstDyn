/**
 * @file LeastSquaresFitter.cpp
 * @brief Implementation of least squares orbit fitter
 */

#include "astdyn/orbit_determination/LeastSquaresFitter.hpp"

#include <algorithm>
#include <cmath>

#include "LeastSquaresRows.hpp"
#include "LeastSquaresStatistics.hpp"
#include "LeastSquaresConstants.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::orbit_determination {

using namespace least_squares;
using StateVector = Eigen::Vector<double, STATE_SIZE>;

LeastSquaresFitter::LeastSquaresFitter() {}

namespace {

/// Rows of @p res in the design matrix of an orbit with @p state at
/// @p epoch.
static DesignRows rows_of(const ObservationResidual& res,
                          const physics::CartesianStateTyped<core::GCRF>& state,
                          time::EpochTDB epoch,
                          const LeastSquaresSteps::STMFunction& stm_func) {
    const auto propagated =
        stm_func(state, epoch, astdyn::time::to_tdb(res.time));
    return observation_rows(res, propagated.second);
}

/// @p current moved by @p dx, with the same outliers.
static FitIterate moved_iterate(
    const FitIterate& current, const StateVector& dx, time::EpochTDB epoch,
    const LeastSquaresSteps::ResidualFunction& residual_func) {
    FitIterate candidate;
    candidate.state = shifted_state(current.state, dx);
    candidate.residuals = residual_func(candidate.state, epoch);
    for (size_t i = 0; i < candidate.residuals.size(); ++i)
        candidate.residuals[i].outlier = current.residuals[i].outlier;
    candidate.rms_arcsec = observation_rms_arcsec(candidate.residuals);
    return candidate;
}

}  // namespace

Eigen::MatrixXd LeastSquaresSteps::build_design_matrix(
    const std::vector<ObservationResidual>& residuals,
    const physics::CartesianStateTyped<core::GCRF>& state, time::EpochTDB epoch,
    STMFunction stm_func) {
    Eigen::MatrixXd A(2 * residuals.size(), STATE_SIZE);
    for (std::size_t i = 0; i < residuals.size(); ++i) {
        const DesignRows A_i = rows_of(residuals[i], state, epoch, stm_func);
        A.row(2 * i) = A_i.row(0);
        A.row(2 * i + 1) = A_i.row(1);
    }
    return A;
}

StateVector LeastSquaresSteps::solve_normal_equations(
    const Eigen::MatrixXd& A, const Eigen::VectorXd& residuals,
    const Eigen::VectorXd& weights, astdyn::Matrix6d& covariance) {
    Eigen::MatrixXd W = weights.asDiagonal();
    astdyn::Matrix6d N = A.transpose() * W * A;
    StateVector b = A.transpose() * W * residuals;
    covariance = N.inverse();
    return N.ldlt().solve(b);
}

int LeastSquaresSteps::reject_outliers(
    std::vector<ObservationResidual>& residuals) {
    if (!outlier_rejection_) return 0;
    const auto rms = component_rms_arcsec(residuals);
    if (!rms) return 0;
    if (*rms > MAX_RMS_FOR_REJECTION_ARCSEC) return 0;
    double threshold = outlier_threshold_ * *rms;
    threshold = std::max(threshold, MIN_REJECTION_THRESHOLD_ARCSEC);
    return mark_outliers(residuals, threshold);
}

void LeastSquaresSteps::compute_statistics(
    const std::vector<ObservationResidual>& residuals, FitResult& result) {
    const ArcsecSums sums = arcsec_sums(residuals);
    result.chi_squared = sums.chi_squared;
    result.num_observations = residuals.size();
    result.num_rejected =
        std::count_if(residuals.begin(), residuals.end(),
                      [](const auto& r) { return r.outlier; });
    if (sums.count > 0)
        fill_fit_rms(result, sums);
    else
        clear_fit_rms(result);
}

StateVector LeastSquaresSteps::correction(const FitIterate& current,
                                          time::EpochTDB epoch,
                                          const STMFunction& stm_func,
                                          astdyn::Matrix6d& covariance) {
    auto A =
        build_design_matrix(current.residuals, current.state, epoch, stm_func);
    // A is in [rad/m], so the residuals are in [rad]; dx in SI (m, m/s).
    const WeightedResiduals weighted = weighted_residuals(current.residuals);
    return solve_normal_equations(A, weighted.values, weighted.weights,
                                  covariance);
}

std::optional<LineSearchStep> LeastSquaresFitter::line_search(
    const FitIterate& current, const StateVector& dx, time::EpochTDB epoch,
    const ResidualFunction& residual_func) {
    double scale = 1.0;
    for (int k = 0; k < LINE_SEARCH_STEPS; ++k) {
        const FitIterate candidate =
            moved_iterate(current, dx * scale, epoch, residual_func);
        if (candidate.rms_arcsec < current.rms_arcsec)
            return LineSearchStep{candidate, scale};
        scale /= 2.0;
    }
    return std::nullopt;
}

void LeastSquaresSteps::refresh_rejections(FitIterate& current) {
    reject_outliers(current.residuals);
    current.rms_arcsec = observation_rms_arcsec(current.residuals);
}

bool LeastSquaresFitter::should_stop_after_step(FitIterate& current,
                                                const FitProblem& problem,
                                                FitResult& result) {
    const StateVector dx_full =
        correction(current, problem.epoch, problem.stm_func, result.covariance);
    const auto step =
        line_search(current, dx_full, problem.epoch, problem.residual_func);
    if (!step) {
        result.converged = dx_full.norm() < tolerance_;
        return true;
    }
    current = step->iterate;
    result.converged = (dx_full * step->scale).norm() < tolerance_;
    return result.converged;
}

FitResult LeastSquaresFitter::fit(
    const physics::CartesianStateTyped<core::GCRF>& initial_state,
    time::EpochTDB epoch, ResidualFunction residual_func,
    STMFunction stm_func) {
    FitResult result;
    result.converged = false;
    result.num_iterations = 0;

    FitIterate current{initial_state, residual_func(initial_state, epoch)};
    current.rms_arcsec = observation_rms_arcsec(current.residuals);
    for (int iter = 0; iter < max_iterations_; ++iter) {
        result.num_iterations = iter + 1;
        if (iter > 0) refresh_rejections(current);
        if (should_stop_after_step(current, {epoch, residual_func, stm_func},
                                   result))
            break;
    }
    result.state = current.state;
    result.residuals = current.residuals;
    compute_statistics(current.residuals, result);
    return result;
}

}  // namespace astdyn::orbit_determination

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

Eigen::MatrixXd LeastSquaresFitter::build_design_matrix(
    const std::vector<ObservationResidual>& residuals,
    const physics::CartesianStateTyped<core::GCRF>& state, time::EpochTDB epoch,
    STMFunction stm_func) {
    int n_obs = residuals.size();
    Eigen::MatrixXd A(2 * n_obs, STATE_SIZE);
    for (int i = 0; i < n_obs; ++i) {
        const auto& res = residuals[i];
        auto [state_at_obs, stm] =
            stm_func(state, epoch, astdyn::time::to_tdb(res.time));
        const DesignRows A_i = observation_rows(res, stm);
        A.row(2 * i) = A_i.row(0);
        A.row(2 * i + 1) = A_i.row(1);
    }
    return A;
}

StateVector LeastSquaresFitter::solve_normal_equations(
    const Eigen::MatrixXd& A, const Eigen::VectorXd& residuals,
    const Eigen::VectorXd& weights, astdyn::Matrix6d& covariance) {
    Eigen::MatrixXd W = weights.asDiagonal();
    astdyn::Matrix6d N = A.transpose() * W * A;
    StateVector b = A.transpose() * W * residuals;
    StateVector dx = N.ldlt().solve(b);
    covariance = N.inverse();
    return dx;
}

int LeastSquaresFitter::reject_outliers(
    std::vector<ObservationResidual>& residuals) {
    if (!outlier_rejection_) return 0;
    const auto rms = component_rms_arcsec(residuals);
    if (!rms) return 0;
    if (*rms > MAX_RMS_FOR_REJECTION_ARCSEC) return 0;
    double threshold = outlier_threshold_ * *rms;
    threshold = std::max(threshold, MIN_REJECTION_THRESHOLD_ARCSEC);
    return mark_outliers(residuals, threshold);
}

void LeastSquaresFitter::compute_statistics(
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

StateVector LeastSquaresFitter::correction(const FitIterate& current,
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
        FitIterate candidate;
        candidate.state = shifted_state(current.state, dx * scale);
        candidate.residuals = residual_func(candidate.state, epoch);
        for (size_t i = 0; i < candidate.residuals.size(); ++i)
            candidate.residuals[i].outlier = current.residuals[i].outlier;
        candidate.rms_arcsec = observation_rms_arcsec(candidate.residuals);
        if (candidate.rms_arcsec < current.rms_arcsec)
            return LineSearchStep{candidate, scale};
        scale /= 2.0;
    }
    return std::nullopt;
}

void LeastSquaresFitter::refresh_rejections(FitIterate& current) {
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
    const FitProblem problem{epoch, residual_func, stm_func};
    FitIterate current{initial_state, residual_func(initial_state, epoch)};
    current.rms_arcsec = observation_rms_arcsec(current.residuals);
    for (int iter = 0; iter < max_iterations_; ++iter) {
        result.num_iterations = iter + 1;
        if (iter > 0) refresh_rejections(current);
        if (should_stop_after_step(current, problem, result)) break;
    }
    result.state = current.state;
    result.residuals = current.residuals;
    compute_statistics(current.residuals, result);
    return result;
}

}  // namespace astdyn::orbit_determination

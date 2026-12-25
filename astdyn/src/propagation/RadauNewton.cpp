/**
 * @file RadauNewton.cpp
 * @brief Simplified Newton iteration of the Radau IIA stage equations.
 */
#include "RadauNewton.hpp"

#include "astdyn/propagation/RadauCoefficients.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace astdyn::propagation::radau {

namespace {

bool solve_stages(const NewtonContext& context,
                  const Eigen::MatrixXd& jacobian, StageProblem problem,
                  StageSlopes& k) {
    const auto lu = newton_matrix_lu(jacobian, problem.h);
    initial_guess(context, problem, k);
    return newton_iterations(context, lu, problem, k);
}

/// State at stage @p i of @p problem with the slopes @p k.
Eigen::VectorXd stage_state(const StageProblem& problem, const StageSlopes& k,
                            int i) {
    Eigen::VectorXd y_s = problem.y;
    for (int j = 0; j < STAGES; ++j) y_s += problem.h * A[i][j] * k[j];
    return y_s;
}

/// k_i - f(t + c_i h, y + h sum_j a_ij k_j) for all stages, stacked.
Eigen::VectorXd stage_residual(const NewtonContext& context,
                               StageProblem problem, const StageSlopes& k) {
    const auto n = problem.y.size();
    Eigen::VectorXd residual(STAGES * n);
    for (int i = 0; i < STAGES; ++i) {
        residual.segment(i * n, n) =
            k[i] -
            context.f(problem.t + C[i] * problem.h, stage_state(problem, k, i));
        context.stats.num_function_evals++;
    }
    return residual;
}

/// Applies the Newton correction; returns its size relative to the slopes.
double apply_correction(StageSlopes& k, const Eigen::VectorXd& delta) {
    const auto n = k[0].size();
    double scale = 0.0;
    for (int i = 0; i < STAGES; ++i) {
        k[i] -= delta.segment(i * n, n);
        scale = std::max(scale, k[i].cwiseAbs().maxCoeff());
    }
    return delta.cwiseAbs().maxCoeff() /
           std::max(scale, CORRECTION_SCALE_FLOOR);
}

/// The field at a point.
struct FieldPoint {
    double t;
    const Eigen::VectorXd& y;
    Eigen::VectorXd slope;
};

/// Derivative of the field at @p point along its component @p j.
static Eigen::VectorXd jacobian_column(const NewtonContext& context,
                                       const FieldPoint& point, int j) {
    Eigen::VectorXd y_pert = point.y;
    const double dy =
        JACOBIAN_PERTURBATION * std::max(std::abs(point.y(j)), 1.0);
    y_pert(j) += dy;
    const Eigen::VectorXd f_pert = context.f(point.t, y_pert);
    context.stats.num_function_evals++;
    return (f_pert - point.slope) / dy;
}

}  // namespace

Eigen::MatrixXd numerical_jacobian(const NewtonContext& context, double t,
                                   const Eigen::VectorXd& y) {
    Eigen::MatrixXd jacobian(y.size(), y.size());
    const FieldPoint point{t, y, context.f(t, y)};
    context.stats.num_function_evals++;
    for (int j = 0; j < y.size(); ++j)
        jacobian.col(j) = jacobian_column(context, point, j);
    return jacobian;
}

void refresh_jacobian(Eigen::MatrixXd& jacobian, const NewtonContext& context,
                      const Walk& walk) {
    if (jacobian.rows() != walk.y.size() ||
        context.stats.num_steps % JACOBIAN_REFRESH_STEPS == 0)
        jacobian = numerical_jacobian(context, walk.t, walk.y);
}

// Simplified Newton on the coupled stage system: the iteration matrix is
// I - h (A kron J), 3n x 3n. Before 2026-12-05 each stage was solved with its
// own I - h a_ii J, a block-diagonal approximation that is not the Newton
// matrix of the method. Measured on a two-body orbit (ten years, tolerance
// 1e-13): same result, 12% fewer force evaluations.
Eigen::PartialPivLU<Eigen::MatrixXd> newton_matrix_lu(
    const Eigen::MatrixXd& jacobian, double h) {
    const auto n = jacobian.rows();
    Eigen::MatrixXd m = Eigen::MatrixXd::Identity(STAGES * n, STAGES * n);
    for (int i = 0; i < STAGES; ++i)
        for (int j = 0; j < STAGES; ++j)
            m.block(i * n, j * n, n, n) -= h * A[i][j] * jacobian;
    return Eigen::PartialPivLU<Eigen::MatrixXd>(m);
}

void initial_guess(const NewtonContext& context, StageProblem problem,
                   StageSlopes& k) {
    for (int i = 0; i < STAGES; ++i) {
        Eigen::VectorXd y_stage = problem.y;
        for (int j = 0; j < i; ++j) y_stage += problem.h * A[i][j] * k[j];
        k[i] = context.f(problem.t + C[i] * problem.h, y_stage);
        context.stats.num_function_evals++;
    }
}

// Converged when the correction is at rounding level of the stage
// derivatives, or when it stops decreasing (rounding reached).
bool newton_iterations(const NewtonContext& context,
                       const Eigen::PartialPivLU<Eigen::MatrixXd>& lu,
                       StageProblem problem, StageSlopes& k) {
    double prev_corr = std::numeric_limits<double>::max();
    for (int sweep = 0;
         sweep < NEWTON_SWEEPS_PER_ITERATION * context.max_newton_iterations;
         ++sweep) {
        const double corr =
            apply_correction(k, lu.solve(stage_residual(context, problem, k)));
        if (!std::isfinite(corr)) return false;
        if (corr < ROUNDING_TOLERANCE) return true;
        if (sweep >= STALL_CHECK_SWEEP && corr > STALL_RATIO * prev_corr)
            return corr < STALLED_TOLERANCE;
        prev_corr = corr;
    }
    return false;
}

bool solve_stages_with_retry(Eigen::MatrixXd& jacobian,
                             const NewtonContext& context,
                             StageProblem problem, StageSlopes& k) {
    if (solve_stages(context, jacobian, problem, k)) return true;
    jacobian = numerical_jacobian(context, problem.t, problem.y);
    return solve_stages(context, jacobian, problem, k);
}

Eigen::VectorXd full_step_state(StageProblem problem, const StageSlopes& k) {
    Eigen::VectorXd y_new = problem.y;
    for (int i = 0; i < STAGES; ++i) y_new += problem.h * B[i] * k[i];
    return y_new;
}

}  // namespace astdyn::propagation::radau

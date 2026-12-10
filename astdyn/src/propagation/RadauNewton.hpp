/**
 * @file RadauNewton.hpp
 * @brief Radau IIA stage equations solved by simplified Newton iteration.
 */
#ifndef ASTDYN_SRC_PROPAGATION_RADAU_NEWTON_HPP
#define ASTDYN_SRC_PROPAGATION_RADAU_NEWTON_HPP

#include "astdyn/propagation/Integrator.hpp"

#include <Eigen/Dense>
#include <vector>

namespace astdyn::propagation::radau {

using StageSlopes = std::vector<Eigen::VectorXd>;

/// The field, its counters and the Newton iteration limit.
struct NewtonContext {
    const DerivativeFunction& f;
    IntegrationStatistics& stats;
    int max_newton_iterations;
};

/// Start time, start state and length of a step.
struct StageProblem {
    double t;
    const Eigen::VectorXd& y;
    double h;
};

/// Current time, state and step of an integration.
struct Walk {
    double t;
    Eigen::VectorXd y;
    double h;
};

/// Finite-difference Jacobian of the field at (t, y).
Eigen::MatrixXd numerical_jacobian(const NewtonContext& context, double t,
                                   const Eigen::VectorXd& y);

/// Recomputes @p jacobian when its size is wrong or every
/// JACOBIAN_REFRESH_STEPS accepted steps.
void refresh_jacobian(Eigen::MatrixXd& jacobian, const NewtonContext& context,
                      const Walk& walk);

/// LU of the Newton matrix I - h (A kron J).
Eigen::PartialPivLU<Eigen::MatrixXd> newton_matrix_lu(
    const Eigen::MatrixXd& jacobian, double h);

/// Explicit first guess of the stage slopes.
void initial_guess(const NewtonContext& context, StageProblem problem,
                   StageSlopes& k);

/// Newton iteration from the current slopes; true if it converged.
bool newton_iterations(const NewtonContext& context,
                       const Eigen::PartialPivLU<Eigen::MatrixXd>& lu,
                       StageProblem problem, StageSlopes& k);

/// Solves the stage equations; if they do not converge, recomputes
/// @p jacobian at the start of the step and tries once more.
bool solve_stages_with_retry(Eigen::MatrixXd& jacobian,
                             const NewtonContext& context,
                             StageProblem problem, StageSlopes& k);

/// State at the end of the step, from the stage slopes.
Eigen::VectorXd full_step_state(StageProblem problem, const StageSlopes& k);

}  // namespace astdyn::propagation::radau

#endif  // ASTDYN_SRC_PROPAGATION_RADAU_NEWTON_HPP

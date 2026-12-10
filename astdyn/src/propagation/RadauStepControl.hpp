/**
 * @file RadauStepControl.hpp
 * @brief Error estimate and step size control of the Radau IIA integrator.
 */
#ifndef ASTDYN_SRC_PROPAGATION_RADAU_STEP_CONTROL_HPP
#define ASTDYN_SRC_PROPAGATION_RADAU_STEP_CONTROL_HPP

#include "RadauNewton.hpp"

#include "astdyn/propagation/RadauIntegrator.hpp"

namespace astdyn::propagation::radau {

/// Solution kept for a step and its estimated error.
struct StepEstimate {
    Eigen::VectorXd y_new;
    Eigen::VectorXd y_err;
};

/// Direction and bounds of the step.
struct StepLimits {
    double direction;  ///< +1 forward, -1 backward
    double min_step_days;
    double max_step_days;
};

/// A step whose stage equations converged.
struct SolvedStep {
    StageProblem problem;
    const StageSlopes& k;
};

/// Tolerance and smallest step of the error control.
struct ErrorControl {
    double tolerance;
    double min_step_days;
};

/// Error-controlled outcome of a step: the solution to keep, the factor for
/// the next step and whether the step is accepted.
struct StepVerdict {
    StepEstimate estimate;
    double factor;
    bool is_accepted;
};

/// Estimates the error of @p step and decides whether to accept it. At the
/// minimum step an error above tolerance is accepted: below the minimum it
/// cannot go, and rejecting forever would be a deadlock.
StepVerdict judge_step(const NewtonContext& context,
                       const Eigen::MatrixXd& jacobian, const SolvedStep& step,
                       const ErrorControl& control);

/// Limits for a step that starts with size @p h.
StepLimits limits_for(double h, const RadauSettings& settings);

/// Richardson extrapolation of the full step @p y_full with two half steps;
/// if the half steps fail, an infinite error that forces a rejection.
StepEstimate richardson(const NewtonContext& context,
                        const Eigen::MatrixXd& jacobian, StageProblem problem,
                        const Eigen::VectorXd& y_full);

/// Largest component-wise relative error of the step from @p y.
double relative_error(const Eigen::VectorXd& y, const StepEstimate& estimate);

/// Factor for the next step from the relative error.
double step_factor(double rel_err, double tolerance);

/// Moves the walk to the end of an accepted step.
void accept(Walk& walk, const Eigen::VectorXd& y_new,
            IntegrationStatistics& stats);

/// Next step after an accepted one: scaled, at most the largest step and
/// not past @p t_target.
double next_step_after_accept(const Walk& walk, double factor,
                              const StepLimits& limits, double t_target);

/// Next step after a rejected one: scaled, at least the smallest step.
double step_after_reject(double h, double factor, const StepLimits& limits);

}  // namespace astdyn::propagation::radau

#endif  // ASTDYN_SRC_PROPAGATION_RADAU_STEP_CONTROL_HPP

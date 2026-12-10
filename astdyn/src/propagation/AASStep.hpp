/**
 * @file AASStep.hpp
 * @brief One AAS step with its size: from the start state, or
 *        time-symmetric.
 */
#ifndef ASTDYN_SRC_PROPAGATION_AAS_STEP_HPP
#define ASTDYN_SRC_PROPAGATION_AAS_STEP_HPP

#include "AASComposition.hpp"

namespace astdyn::propagation::aas {

/// Time left to the target and the direction of the integration.
struct StepRequest {
    double remaining;
    double direction;
};

/// Takes one step toward the target; returns its length (positive).
double take_step(const StepTarget& target, const AASSettings& settings,
                 StepRequest request);

/// Throws std::runtime_error if @p t is not at @p target (step limit).
void throw_if_not_reached(double t, double target);

}  // namespace astdyn::propagation::aas

#endif  // ASTDYN_SRC_PROPAGATION_AAS_STEP_HPP

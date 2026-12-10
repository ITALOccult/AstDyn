/**
 * @file AASComposition.hpp
 * @brief Drift-kick Yoshida composition of one AAS step.
 */
#ifndef ASTDYN_SRC_PROPAGATION_AAS_COMPOSITION_HPP
#define ASTDYN_SRC_PROPAGATION_AAS_COMPOSITION_HPP

#include "AASState.hpp"

namespace astdyn::propagation::aas {

/// What a step works on: the field, the walk, its compensated sums and the
/// counters.
struct StepTarget {
    const DerivativeFunction& f;
    Walk& walk;
    AASCompensation& compensation;
    IntegrationStatistics& stats;
};

/// Applies one composed step of length @p ds (order 4 or 6) to the walk's
/// q, p and matrix; the time of the walk is left to the caller.
void symplectic_step(const StepTarget& target, const AASSettings& settings,
                     double ds);

}  // namespace astdyn::propagation::aas

#endif  // ASTDYN_SRC_PROPAGATION_AAS_COMPOSITION_HPP

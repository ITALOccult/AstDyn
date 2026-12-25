/**
 * @file PropagatorForceField.cpp
 * @brief Propagator::force_field: the forces the STM differentiates.
 */
#include "astdyn/propagation/Propagator.hpp"

namespace astdyn::propagation {

// Built lazily, as in compute_derivatives(): set_settings() drops it.
const ForceField& RawPropagation::force_field() {
    if (!force_field_)
        force_field_ = std::make_shared<ForceField>(settings_, ephemeris_);
    return *force_field_;
}

}  // namespace astdyn::propagation

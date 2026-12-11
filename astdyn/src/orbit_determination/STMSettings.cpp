/**
 * @file STMSettings.cpp
 * @brief Names of the STM options in the configuration files.
 */
#include "astdyn/orbit_determination/STMSettings.hpp"

#include <stdexcept>

namespace astdyn::orbit_determination {

void select_stm_jacobian(STMSettings& settings, const std::string& name) {
    const bool is_known =
        name == "gravity" || name == "force_field" || name == "numerical";
    if (!is_known)
        throw std::invalid_argument("stm.jacobian: unknown value '" + name +
                                    "' (gravity, force_field, numerical)");
    settings.use_numerical_jacobian = (name == "numerical");
    settings.use_force_field_jacobian = (name == "force_field");
}

void select_stm_integrator(STMSettings& settings, const std::string& name) {
    if (name != "dedicated" && name != "propagator")
        throw std::invalid_argument("stm.integrator: unknown value '" + name +
                                    "' (dedicated, propagator)");
    settings.use_propagator_integrator = (name == "propagator");
}

void select_stm_transport(STMSettings& settings, const std::string& name) {
    if (name != "tensor" && name != "integrator")
        throw std::invalid_argument("stm.transport: unknown value '" + name +
                                    "' (tensor, integrator)");
    settings.is_transport_with_integrator = (name == "integrator");
}

}  // namespace astdyn::orbit_determination

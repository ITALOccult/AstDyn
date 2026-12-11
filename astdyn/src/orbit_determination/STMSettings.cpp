/**
 * @file STMSettings.cpp
 * @brief Names of the STM options in the configuration files.
 */
#include "astdyn/orbit_determination/STMSettings.hpp"

#include "astdyn/propagation/Integrator.hpp"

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
    const bool is_known =
        name == "auto" || name == "propagator" || name == "dedicated";
    if (!is_known)
        throw std::invalid_argument("stm.integrator: unknown value '" + name +
                                    "' (auto, propagator, dedicated)");
    settings.use_propagator_integrator = (name != "dedicated");
    settings.is_dedicated_fallback_allowed = (name == "auto");
}

void select_stm_transport(STMSettings& settings, const std::string& name) {
    if (name != "tensor" && name != "integrator")
        throw std::invalid_argument("stm.transport: unknown value '" + name +
                                    "' (tensor, integrator)");
    settings.is_transport_with_integrator = (name == "integrator");
}

bool is_integrator_used_for_stm(const STMSettings& settings,
                                const propagation::Integrator* integrator) {
    if (!settings.use_propagator_integrator) return false;
    if (!settings.is_dedicated_fallback_allowed) return true;
    return integrator && integrator->integrates_variational_equations();
}

}  // namespace astdyn::orbit_determination

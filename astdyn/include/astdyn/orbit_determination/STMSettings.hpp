/**
 * @file STMSettings.hpp
 * @brief How the state transition matrix of a fit is integrated.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_STM_SETTINGS_HPP
#define ASTDYN_ORBIT_DETERMINATION_STM_SETTINGS_HPP

#include "astdyn/orbit_determination/ODDefaults.hpp"

#include <string>

namespace astdyn::orbit_determination {

/**
 * @brief STM computation settings.
 *
 * The defaults are the behaviour of every release up to 3.x: a dedicated
 * RKF78 and the gravity Jacobian (Sun and planets as point masses).
 */
struct STMSettings {
    /// Jacobian by central differences of the propagator's derivatives
    /// (OrbFit style). Wins over use_force_field_jacobian.
    bool use_numerical_jacobian = false;
    double differentiation_step = STM_DIFFERENTIATION_STEP_AU;
    /// Jacobian of the propagator's own ForceField: every term of the
    /// trajectory (asteroids, relativity with dA/dv, Earth J2,
    /// non-gravitational), with the same switches.
    bool use_force_field_jacobian = false;
    /// Integrate the STM with the integrator chosen for the propagation
    /// (same type and tolerance) instead of the dedicated RKF78.
    bool use_propagator_integrator = false;
    /// Occultation uncertainty: Phi and the nominal state at the event from
    /// AstDynEngine::transition_matrix (the propagation's integrator and
    /// every force) instead of the state transition tensor's own AAS
    /// kernel; the tensor still supplies Psi (bias, skewness, index N).
    bool is_transport_with_integrator = false;
};

/// Configuration key "stm.jacobian": "gravity" (default), "force_field" or
/// "numerical". @throws std::invalid_argument on any other name.
void select_stm_jacobian(STMSettings& settings, const std::string& name);

/// Configuration key "stm.integrator": "dedicated" (default, RKF78) or
/// "propagator". @throws std::invalid_argument on any other name.
void select_stm_integrator(STMSettings& settings, const std::string& name);

/// Configuration key "stm.transport": "tensor" (default) or "integrator".
/// @throws std::invalid_argument on any other name.
void select_stm_transport(STMSettings& settings, const std::string& name);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_STM_SETTINGS_HPP

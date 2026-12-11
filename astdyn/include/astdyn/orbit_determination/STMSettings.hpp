/**
 * @file STMSettings.hpp
 * @brief How the state transition matrix of a fit is integrated.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_STM_SETTINGS_HPP
#define ASTDYN_ORBIT_DETERMINATION_STM_SETTINGS_HPP

#include "astdyn/orbit_determination/ODDefaults.hpp"

#include <string>

namespace astdyn::propagation {
class Integrator;
}

namespace astdyn::orbit_determination {

/**
 * @brief STM computation settings.
 *
 * Since 4.2.0 the defaults are coherent with the propagation: the
 * ForceField Jacobian, the propagation's integrator when it can carry the
 * variational equations (otherwise the dedicated RKF78) and, for the
 * occultation uncertainty, Phi from that integrator. Up to 4.1.0 the
 * defaults were a dedicated RKF78, the gravity Jacobian (Sun and planets
 * as point masses) and the tensor's own Phi: "stm.integrator: dedicated",
 * "stm.jacobian: gravity", "stm.transport: tensor" restore them.
 */
struct STMSettings {
    /// Jacobian by central differences of the propagator's derivatives
    /// (OrbFit style). Wins over use_force_field_jacobian.
    bool use_numerical_jacobian = false;
    double differentiation_step = STM_DIFFERENTIATION_STEP_AU;
    /// Jacobian of the propagator's own ForceField: every term of the
    /// trajectory (asteroids, relativity with dA/dv, Earth J2,
    /// non-gravitational), with the same switches.
    bool use_force_field_jacobian = true;
    /// Integrate the STM with the integrator chosen for the propagation
    /// (same type and tolerance) instead of the dedicated RKF78.
    bool use_propagator_integrator = true;
    /// When the propagation's integrator cannot carry the STM (RK4,
    /// SABA4, ...) the dedicated RKF78 takes over instead of an error.
    bool is_dedicated_fallback_allowed = true;
    /// Occultation uncertainty: Phi and the nominal state at the event from
    /// AstDynEngine::transition_matrix (the propagation's integrator and
    /// every force) instead of the state transition tensor's own AAS
    /// kernel; the tensor still supplies Psi (bias, skewness, index N).
    bool is_transport_with_integrator = true;
};

/// Configuration key "stm.jacobian": "force_field" (default), "gravity" or
/// "numerical". @throws std::invalid_argument on any other name.
void select_stm_jacobian(STMSettings& settings, const std::string& name);

/// Configuration key "stm.integrator": "auto" (default: the propagation's
/// integrator, or the dedicated RKF78 when it cannot carry the STM),
/// "propagator" (that integrator or an error) or "dedicated" (RKF78).
/// @throws std::invalid_argument on any other name.
void select_stm_integrator(STMSettings& settings, const std::string& name);

/// Configuration key "stm.transport": "integrator" (default) or "tensor".
/// @throws std::invalid_argument on any other name.
void select_stm_transport(STMSettings& settings, const std::string& name);

/// Whether the STM goes to @p integrator rather than the dedicated RKF78:
/// with the fallback allowed, only an integrator that carries the
/// variational equations is used; without it, any (and
/// StateTransitionMatrix::set_integrator refuses one that cannot).
bool is_integrator_used_for_stm(const STMSettings& settings,
                                const propagation::Integrator* integrator);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_STM_SETTINGS_HPP

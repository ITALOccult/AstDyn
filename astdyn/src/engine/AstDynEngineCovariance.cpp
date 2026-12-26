/**
 * @file AstDynEngineCovariance.cpp
 * @brief AstDynEngine: state transition matrix with the configured
 *        integrator and forces.
 */
#include "astdyn/AstDynEngine.hpp"

namespace astdyn {

// As in the occultation uncertainty since 3.x: the top-level SPK only
// overrides when set, and the variational equations are heliocentric
// ecliptic.
propagation::PropagatorSettings EngineDynamics::covariance_forces() const {
    propagation::PropagatorSettings settings = config_.propagator_settings;
    if (!config_.asteroid_ephemeris_file.empty())
        settings.asteroid_ephemeris_file = config_.asteroid_ephemeris_file;
    settings.integrate_in_ecliptic = true;
    settings.baricentric_integration = false;
    return settings;
}

orbit_determination::STMResult<core::ECLIPJ2000>
EngineDynamics::transition_matrix(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& x0,
    time::EpochTDB t) {
    std::shared_ptr<propagation::Integrator> integrator = create_integrator();
    integrator->enable_variational_equations();
    auto propagator = std::make_shared<propagation::Propagator>(
        integrator, ephemeris_, covariance_forces());
    orbit_determination::STMSettings settings = config_.stm;
    settings.use_force_field_jacobian = !settings.use_numerical_jacobian;
    orbit_determination::StateTransitionMatrix<core::ECLIPJ2000> stm(
        propagator, ephemeris_);
    stm.apply_settings(settings);
    if (orbit_determination::is_integrator_used_for_stm(settings,
                                                        integrator.get()))
        stm.set_integrator(integrator);
    return stm.compute(x0, t);
}

}  // namespace astdyn

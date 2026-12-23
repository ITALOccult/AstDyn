#ifndef ASTDYN_ORBIT_FITTER_HPP
#define ASTDYN_ORBIT_FITTER_HPP

#include "astdyn/orbit_determination/DifferentialCorrector.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/core/physics_state.hpp"
#include <memory>

namespace astdyn::orbit_determination {

/**
 * @brief High-level service for orbit fitting.
 *
 * Encapsulates the orchestration of ResidualCalculator, STM, and
 * DifferentialCorrector.
 */
template <typename Frame>
class OrbitFitter {
public:
    OrbitFitter(std::shared_ptr<ephemeris::PlanetaryEphemeris> eph,
                std::shared_ptr<propagation::Propagator> prop)
        : ephemeris_(eph), propagator_(prop) {
        auto residual_calc = std::make_shared<ResidualCalculator<Frame>>(
            ephemeris_, propagator_);
        stm_ = std::make_shared<StateTransitionMatrix<Frame>>(propagator_,
                                                             ephemeris_);
        corrector_ = std::make_unique<DifferentialCorrector<Frame>>(
            residual_calc, stm_);
    }

    void set_corrections(bool aberration, bool light_time) {
        auto rc = corrector_->get_residual_calculator();
        if (rc) {
            rc->set_aberration_correction(aberration);
            rc->set_light_time_correction(light_time);
        }
    }

    /// Solar deflection of the computed Gaia positions.
    void set_gaia_light_deflection(bool enable) {
        corrector_->get_residual_calculator()->set_gaia_light_deflection(
            enable);
    }

    /// Computed Gaia positions at the photocentre of a sphere of this radius
    /// [m]; 0: at the centre.
    void set_gaia_photocentre_radius(double radius_m) {
        corrector_->get_residual_calculator()->set_gaia_photocentre_radius(
            radius_m);
    }

    /**
     * @brief How the partial derivatives are integrated.
     *
     * @param integrator Integrator of the STM when
     *        is_integrator_used_for_stm() says so (normally a new instance
     *        of the propagation's one); otherwise the dedicated RKF78 stays.
     * @throws std::invalid_argument when stm.integrator is "propagator" and
     *         that integrator cannot carry the STM.
     */
    void configure_stm(const STMSettings& settings,
                       std::shared_ptr<propagation::Integrator> integrator) {
        stm_->apply_settings(settings);
        if (is_integrator_used_for_stm(settings, integrator.get()))
            stm_->set_integrator(std::move(integrator));
    }

    DifferentialCorrectorResult<Frame> fit(
        const std::vector<observations::OpticalObservation>& obs,
        const physics::CartesianStateTyped<Frame>& initial_state,
        const DifferentialCorrectorSettings& settings) {
        return corrector_->fit(obs, initial_state, settings);
    }

    /// O - C of @p obs for @p state, with the corrections of the fit.
    std::vector<ObservationResidual> residuals(
        const std::vector<observations::OpticalObservation>& obs,
        const physics::CartesianStateTyped<Frame>& state) const {
        return corrector_->get_residual_calculator()->compute_residuals(obs,
                                                                        state);
    }

private:
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    std::shared_ptr<propagation::Propagator> propagator_;
    std::shared_ptr<StateTransitionMatrix<Frame>> stm_;
    std::unique_ptr<DifferentialCorrector<Frame>> corrector_;
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_FITTER_HPP

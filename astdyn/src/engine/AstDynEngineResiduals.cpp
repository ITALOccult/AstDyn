/**
 * @file AstDynEngineResiduals.cpp
 * @brief O - C of the loaded observations for the current orbit.
 */
#include "FrameStates.hpp"
#include "astdyn/AstDynEngine.hpp"

#include <stdexcept>

namespace astdyn {

template <typename Frame>
std::vector<orbit_determination::ObservationResidual>
AstDynEngine::residuals_in_frame() {
    orbit_determination::OrbitFitter<Frame> fitter(ephemeris_, propagator_);
    // As in the fit: astrometric positions, without annual aberration.
    fitter.set_corrections(false, config_.light_time_correction);
    const auto state = state_in_frame<Frame>(
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_));
    return fitter.residuals(obs_context_.observations(), state);
}

std::vector<orbit_determination::ObservationResidual>
AstDynEngine::orbit_residuals() {
    if (!has_orbit_)
        throw std::runtime_error("No orbit for the residuals");
    return propagator_->settings().integrate_in_ecliptic
               ? residuals_in_frame<core::ECLIPJ2000>()
               : residuals_in_frame<core::GCRF>();
}

}  // namespace astdyn

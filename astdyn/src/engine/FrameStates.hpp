#pragma once
/// The ecliptic state of an orbit in the frame the propagator integrates in,
/// and the corrections of the places computed from it.

#include <type_traits>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/physics_state.hpp"

namespace astdyn {

template <typename Frame>
inline physics::CartesianStateTyped<Frame> state_in_frame(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& s) {
    if constexpr (std::is_same_v<Frame, core::ECLIPJ2000>) {
        return s;
    } else {
        using coordinates::ReferenceFrame;
        auto pos_f = ReferenceFrame::transform_pos<core::ECLIPJ2000, Frame>(
            s.position, s.epoch);
        auto vel_f = ReferenceFrame::transform_vel<core::ECLIPJ2000, Frame>(
            s.position, s.velocity, s.epoch);
        return physics::CartesianStateTyped<Frame>(s.epoch, pos_f, vel_f,
                                                   s.gm);
    }
}

/// Astrometric places, as the observations are published: no annual aberration
/// (~20" on every residual), the Sun's deflection and the photocentre only for
/// Gaia.
template <typename Fitter>
void use_astrometric_places(Fitter& fitter, const AstDynConfig& config) {
    fitter.set_corrections(false, config.light_time_correction);
    fitter.set_gaia_light_deflection(config.fit_gaia_light_deflection);
    fitter.set_gaia_photocentre_radius(
        config.fit_gaia_photocentre
            ? config.fit_target_diameter_km / 2.0 * constants::METERS_PER_KM
            : 0.0);
}

}  // namespace astdyn

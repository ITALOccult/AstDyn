#pragma once
/// Augmented state (state + row-major STM) and the geometric partials of
/// the state transition matrix computation.

#include <Eigen/Dense>
#include <type_traits>

#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/propagation/Propagator.hpp"

namespace astdyn::orbit_determination::stm {

using StateVector = Eigen::Matrix<double, STATE_SIZE, 1>;

/// Frame of the variational integration.
enum class IntegrationFrame { NATIVE, ECLIPTIC };

/// GCRF <-> ECLIPJ2000 rotation of a 6-component state.
struct EclipticRotation {
    astdyn::Matrix6d gcrf_to_ecliptic;
    astdyn::Matrix6d ecliptic_to_gcrf;
};

/// ECLIPTIC when the propagator integrates in the ecliptic frame.
IntegrationFrame integration_frame_of(
    const std::shared_ptr<propagation::Propagator>& propagator);
/// State followed by the identity STM.
Eigen::VectorXd augmented_initial(const StateVector& state);
/// The STM stored in the augmented vector.
astdyn::Matrix6d phi_of(const Eigen::VectorXd& y);
/// Derivative of the augmented vector.
Eigen::VectorXd augmented_derivative_of(const Eigen::VectorXd& f_state,
                                        const astdyn::Matrix6d& phi_dot);
/// The 6x6 rotations between GCRF and ECLIPJ2000.
const EclipticRotation& ecliptic_rotation();
/// Central-difference Jacobian of the propagator's dynamics.
/// A = df/dy from the propagator's ForceField: every term of the forces,
/// in the frame and units of compute_derivatives().
astdyn::Matrix6d force_field_jacobian(propagation::Propagator& propagator,
                                      time::EpochTDB t,
                                      const Eigen::VectorXd& state);

astdyn::Matrix6d numerical_jacobian(propagation::Propagator& propagator,
                                    time::EpochTDB t,
                                    const Eigen::VectorXd& state, double step);
/// Gradient of a point-mass acceleration [1/d^2].
Eigen::Matrix3d point_mass_gradient(const astdyn::Vector3d& r, double mu);
/// d(RA cos Dec, Dec)/d(rho) in GCRF [rad/m].
Eigen::Matrix<double, 2, SPACE_DIMENSIONS> radec_partials_gcrf(
    const Eigen::Vector3d& rho_vec);
/// A barycentric position [m] in AU, in the propagator's frame.
Eigen::Vector3d integration_position_au(
    const Eigen::Vector3d& position_m,
    const propagation::PropagatorSettings& settings);

/// The state, in the integration frame [AU, AU/d].
template <typename Frame>
StateVector state_in(const physics::CartesianStateTyped<Frame>& s,
                     IntegrationFrame frame) {
    if (frame == IntegrationFrame::ECLIPTIC)
        return s.template cast_frame<core::ECLIPJ2000>().to_eigen_au_aud();
    return s.to_eigen_au_aud();
}

/// The integrated state back in Frame.
template <typename Frame>
physics::CartesianStateTyped<Frame> state_from(
    const Eigen::VectorXd& y, time::EpochTDB t,
    physics::GravitationalParameter gm, IntegrationFrame frame) {
    if (frame == IntegrationFrame::ECLIPTIC)
        return physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(
                   t, y.head<STATE_SIZE>(), gm)
            .template cast_frame<Frame>();
    return physics::CartesianStateTyped<Frame>::from_au_aud(
        t, y.head<STATE_SIZE>(), gm);
}

/// Final state and STM in Frame from the integrated augmented vector.
template <typename Frame>
STMResult<Frame> stm_result_of(const Eigen::VectorXd& y, time::EpochTDB t,
                               const physics::CartesianStateTyped<Frame>& s0,
                               IntegrationFrame frame) {
    const auto final_state = state_from<Frame>(y, t, s0.gm, frame);
    const astdyn::Matrix6d phi_integrated = phi_of(y);
    astdyn::Matrix6d phi = phi_integrated;
    if (frame == IntegrationFrame::ECLIPTIC &&
        !std::is_same_v<Frame, core::ECLIPJ2000>) {
        // Phi_GCRF = R_E2G * Phi_ECL * R_G2E
        const auto& rotation = ecliptic_rotation();
        phi = rotation.ecliptic_to_gcrf * phi_integrated *
              rotation.gcrf_to_ecliptic;
    }
    return {phi, final_state};
}

/// d(x_GCRF)/d(x_Frame).
template <typename Frame>
Eigen::Matrix3d rotation_to_gcrf(time::EpochTDB epoch) {
    if constexpr (std::is_same_v<Frame, core::GCRF>) {
        return Eigen::Matrix3d::Identity();
    } else {
        return coordinates::ReferenceFrame::get_rotation<Frame, core::GCRF>(
                   epoch)
            .to_eigen();
    }
}

}  // namespace astdyn::orbit_determination::stm

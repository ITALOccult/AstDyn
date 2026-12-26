#include "StmAugmented.hpp"

#include <algorithm>
#include <cmath>

#include "StmConstants.hpp"

namespace astdyn::orbit_determination::stm {

IntegrationFrame integration_frame_of(
    const std::shared_ptr<propagation::Propagator>& propagator) {
    const bool use_ecl =
        (propagator && propagator->settings().integrate_in_ecliptic);
    return use_ecl ? IntegrationFrame::ECLIPTIC : IntegrationFrame::NATIVE;
}

Eigen::VectorXd augmented_initial(const StateVector& state) {
    Eigen::VectorXd y0(STATE_WITH_STM_SIZE);
    y0.head<STATE_SIZE>() = state;
    for (int i = 0; i < STATE_SIZE; ++i) {
        for (int j = 0; j < STATE_SIZE; ++j)
            y0[STATE_SIZE + i * STATE_SIZE + j] = (i == j) ? 1.0 : 0.0;
    }
    return y0;
}

astdyn::Matrix6d phi_of(const Eigen::VectorXd& y) {
    astdyn::Matrix6d phi;
    for (int i = 0; i < STATE_SIZE; ++i) {
        for (int j = 0; j < STATE_SIZE; ++j)
            phi(i, j) = y[STATE_SIZE + i * STATE_SIZE + j];
    }
    return phi;
}

Eigen::VectorXd augmented_derivative_of(const Eigen::VectorXd& f_state,
                                        const astdyn::Matrix6d& phi_dot) {
    Eigen::VectorXd dy(STATE_WITH_STM_SIZE);
    dy.segment<STATE_SIZE>(0) = f_state;
    for (int i = 0; i < STATE_SIZE; ++i) {
        for (int j = 0; j < STATE_SIZE; ++j)
            dy[STATE_SIZE + i * STATE_SIZE + j] = phi_dot(i, j);
    }
    return dy;
}

namespace {

EclipticRotation make_ecliptic_rotation() {
    const Eigen::Matrix3d rot_g2e =
        coordinates::ReferenceFrame::get_rotation<core::GCRF,
                                                  core::ECLIPJ2000>()
            .to_eigen();
    const Eigen::Matrix3d rot_e2g = rot_g2e.transpose();
    EclipticRotation r{astdyn::Matrix6d::Zero(), astdyn::Matrix6d::Zero()};
    r.gcrf_to_ecliptic.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, 0) =
        rot_g2e;
    r.gcrf_to_ecliptic.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(
        SPACE_DIMENSIONS, SPACE_DIMENSIONS) = rot_g2e;
    r.ecliptic_to_gcrf.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, 0) =
        rot_e2g;
    r.ecliptic_to_gcrf.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(
        SPACE_DIMENSIONS, SPACE_DIMENSIONS) = rot_e2g;
    return r;
}

}  // namespace

const EclipticRotation& ecliptic_rotation() {
    static const EclipticRotation rotation = make_ecliptic_rotation();
    return rotation;
}

/// @p state with @p step added to its component @p j.
static Eigen::VectorXd stepped(Eigen::VectorXd state, int j, double step) {
    state[j] += step;
    return state;
}

// Numerical Jacobian (matching OrbFit behavior): A = df/dy by central
// finite differences.
astdyn::Matrix6d numerical_jacobian(propagation::Propagator& propagator,
                                    time::EpochTDB t,
                                    const Eigen::VectorXd& state, double step) {
    astdyn::Matrix6d A = astdyn::Matrix6d::Zero();
    for (int j = 0; j < STATE_SIZE; j++) {
        const Eigen::VectorXd after =
            propagator.compute_derivatives(t, stepped(state, j, step));
        A.col(j) = (after - propagator.compute_derivatives(
                                t, stepped(state, j, -step))) /
                   (2.0 * step);
    }
    return A;
}

astdyn::Matrix6d force_field_jacobian(propagation::Propagator& propagator,
                                      time::EpochTDB t,
                                      const Eigen::VectorXd& state) {
    const propagation::AccelerationJacobian partials =
        propagator.force_field().acceleration_jacobian(
            t, state.head<SPACE_DIMENSIONS>(),
            state.tail<SPACE_DIMENSIONS>());
    astdyn::Matrix6d A = astdyn::Matrix6d::Zero();
    A.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, SPACE_DIMENSIONS) =
        Eigen::Matrix3d::Identity();
    A.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(SPACE_DIMENSIONS, 0) =
        partials.d_position;
    A.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(SPACE_DIMENSIONS,
                                                SPACE_DIMENSIONS) =
        partials.d_velocity;
    return A;
}

Eigen::Matrix3d point_mass_gradient(const astdyn::Vector3d& r, double mu) {
    double r_mag = r.norm();
    double r3 = r_mag * r_mag * r_mag;
    double r5 = r3 * r_mag * r_mag;
    Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d r_outer_r = r * r.transpose();
    return (-mu / r3) * I + (GRAVITY_GRADIENT_FACTOR * mu / r5) * r_outer_r;
}

Eigen::Matrix<double, 2, SPACE_DIMENSIONS> radec_partials_gcrf(
    const Eigen::Vector3d& rho_vec) {
    double rho = rho_vec.norm();
    double rho2 = rho * rho;
    double rho_xy2 = rho_vec.x() * rho_vec.x() + rho_vec.y() * rho_vec.y();
    double cos_dec = std::sqrt(rho_xy2) / rho;
    // Handle singularity at poles
    if (rho_xy2 < MIN_RHO_XY2_M2) rho_xy2 = MIN_RHO_XY2_M2;
    Eigen::Matrix<double, 2, SPACE_DIMENSIONS> d;
    // d(alpha cos dec)/dx = (-y / rho_xy2) cos(dec), .../dy = x / rho_xy2
    d(0, 0) = -rho_vec.y() / rho_xy2 * cos_dec;
    d(0, 1) = rho_vec.x() / rho_xy2 * cos_dec;
    d(0, 2) = 0.0;
    // sin(dec) = z/rho: d(dec)/dx = -x z / (rho^2 sqrt(rho^2 - z^2))
    double sqrt_rho2_mz2 = std::max(
        MIN_DEC_DENOMINATOR_M, std::sqrt(rho2 - rho_vec.z() * rho_vec.z()));
    d(1, 0) = -rho_vec.x() * rho_vec.z() / (rho2 * sqrt_rho2_mz2);
    d(1, 1) = -rho_vec.y() * rho_vec.z() / (rho2 * sqrt_rho2_mz2);
    d(1, 2) = sqrt_rho2_mz2 / rho2;
    return d;
}

Eigen::Vector3d integration_position_au(
    const Eigen::Vector3d& position_m,
    const propagation::PropagatorSettings& settings) {
    static const math::RotationMatrix<core::GCRF, core::ECLIPJ2000> rot_ecl =
        coordinates::ReferenceFrame::get_rotation<core::GCRF,
                                                  core::ECLIPJ2000>();
    Eigen::Vector3d position_au = position_m / METERS_PER_AU;
    if (settings.integrate_in_ecliptic)
        position_au = rot_ecl.to_eigen() * position_au;
    return position_au;
}

}  // namespace astdyn::orbit_determination::stm

/**
 * @file StateTransitionMatrix.cpp
 * @brief Implementation of state transition matrix computation
 * @author ITALOccult AstDyn Team
 * @date 2025-11-24
 */

#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"

#include <stdexcept>

#include "StmAugmented.hpp"
#include "StmConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/Instantiation.hpp"

namespace astdyn::orbit_determination {

using namespace astdyn::propagation;

template <typename Frame>
StmConfiguration<Frame>::StmConfiguration(
    std::shared_ptr<propagation::Propagator> propagator,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem)
    : propagator_(propagator), ephemeris_(ephem) {
    // STM always uses a dedicated high-precision RKF78 integrator
    // to avoid interference with the propagator's integrator and ensure
    // stability
    integrator_ = std::make_shared<RKF78Integrator>(stm::STM_INITIAL_STEP_DAYS,
                                                    stm::STM_TOLERANCE);
}

template <typename Frame>
STMResult<Frame> StateTransitionMatrix<Frame>::compute(
    const physics::CartesianStateTyped<Frame>& initial,
    time::EpochTDB target_time) {
    return propagate_with_stm(initial, target_time);
}

template <typename Frame>
typename StateTransitionMatrix<Frame>::ObservationPartials
StateTransitionMatrix<Frame>::compute_with_partials(
    const physics::CartesianStateTyped<Frame>& initial,
    time::EpochTDB target_time,
    const math::Vector3<core::GCRF, physics::Distance>& observer_pos) {
    auto stm_result = propagate_with_stm(initial, target_time);
    auto obs_partials =
        compute_observation_partials(stm_result.final_state, observer_pos);

    return {stm_result.phi, obs_partials, stm_result.final_state};
}

template <typename Frame>
std::vector<typename StateTransitionMatrix<Frame>::ObservationPartials>
StateTransitionMatrix<Frame>::compute_batch(
    const physics::CartesianStateTyped<Frame>& initial,
    const std::vector<time::EpochTDB>& target_times,
    const std::vector<math::Vector3<core::GCRF, physics::Distance>>&
        observer_positions) {
    if (target_times.empty()) return {};
    auto stm_results = propagate_with_stm_batch(initial, target_times);
    std::vector<ObservationPartials> results;
    results.reserve(target_times.size());
    for (size_t i = 0; i < target_times.size(); ++i) {
        auto obs_partials = compute_observation_partials(
            stm_results[i].final_state, observer_positions[i]);
        results.push_back(
            {stm_results[i].phi, obs_partials, stm_results[i].final_state});
    }
    return results;
}

template <typename Frame>
Eigen::VectorXd StmDynamics<Frame>::augmented_derivative(
    double t_val, const Eigen::VectorXd& y) {
    const auto t_tdb = time::EpochTDB::from_mjd(t_val);
    const Eigen::VectorXd state = y.head<STATE_SIZE>();
    const astdyn::Matrix6d phi = stm::phi_of(y);
    Eigen::VectorXd f_state = propagator_->compute_derivatives(t_tdb, state);
    astdyn::Matrix6d phi_dot = compute_jacobian(t_tdb, state) * phi;
    return stm::augmented_derivative_of(f_state, phi_dot);
}

// Unified Strategy: always integrate in ECLIPJ2000 AU/day internally if the
// propagator is configured for the ecliptic.
template <typename Frame>
STMResult<Frame> StateTransitionMatrix<Frame>::propagate_with_stm(
    const physics::CartesianStateTyped<Frame>& initial,
    time::EpochTDB target_time) {
    const auto frame = stm::integration_frame_of(propagator_);
    const Eigen::VectorXd y0 =
        stm::augmented_initial(stm::state_in(initial, frame));
    auto f_augmented = [this](double t_val,
                              const Eigen::VectorXd& y) -> Eigen::VectorXd {
        return augmented_derivative(t_val, y);
    };
    Eigen::VectorXd yf = integrator_->integrate(
        f_augmented, y0, initial.epoch.mjd(), target_time.mjd());
    return stm::stm_result_of(yf, target_time, initial, frame);
}

namespace {

static std::vector<double> mjds_of(const std::vector<time::EpochTDB>& epochs) {
    std::vector<double> mjds;
    mjds.reserve(epochs.size());
    for (const auto& t : epochs) mjds.push_back(t.mjd());
    return mjds;
}

}  // namespace

template <typename Frame>
std::vector<STMResult<Frame>>
StateTransitionMatrix<Frame>::propagate_with_stm_batch(
    const physics::CartesianStateTyped<Frame>& initial,
    const std::vector<time::EpochTDB>& target_times) {
    const auto frame = stm::integration_frame_of(propagator_);
    auto f_augmented = [this](double t_val,
                              const Eigen::VectorXd& y) -> Eigen::VectorXd {
        return augmented_derivative(t_val, y);
    };
    std::vector<Eigen::VectorXd> y_results = integrator_->integrate_at(
        f_augmented, stm::augmented_initial(stm::state_in(initial, frame)),
        initial.epoch.mjd(), mjds_of(target_times));
    std::vector<STMResult<Frame>> results;
    results.reserve(y_results.size());
    for (size_t i = 0; i < y_results.size(); ++i)
        results.push_back(
            stm::stm_result_of(y_results[i], target_times[i], initial, frame));
    return results;
}

template <typename Frame>
astdyn::Matrix6d StmDynamics<Frame>::compute_jacobian(
    time::EpochTDB t, const Eigen::VectorXd& state) {
    if (use_numerical_jacobian_)
        return stm::numerical_jacobian(*propagator_, t, state, diff_step_);
    if (use_force_field_jacobian_)
        return stm::force_field_jacobian(*propagator_, t, state);
    return analytical_jacobian(t, state);
}

// Analytical gravity Jacobian (legacy AstDyn behavior).
template <typename Frame>
astdyn::Matrix6d StmDynamics<Frame>::analytical_jacobian(
    time::EpochTDB t, const Eigen::VectorXd& state) {
    astdyn::Matrix6d A = astdyn::Matrix6d::Zero();
    A.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, SPACE_DIMENSIONS) =
        Eigen::Matrix3d::Identity();
    const Eigen::Vector3d r_ast = state.head<SPACE_DIMENSIONS>();
    const double mu_sun = propagator_->settings().central_body_gm;
    // 1. Central body (Sun) partials
    A.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(SPACE_DIMENSIONS, 0) =
        compute_acceleration_position_partial(r_ast, mu_sun);
    // 2. Planetary perturbations partials (Analytical)
    if (propagator_->settings().include_planets)
        add_planetary_partials(A, t, r_ast);
    return A;
}

template <typename Frame>
void StmDynamics<Frame>::add_planetary_partials(astdyn::Matrix6d& A,
                                                time::EpochTDB t,
                                                const Eigen::Vector3d& r_ast) {
    auto actual_ephem = ephemeris_
                            ? ephemeris_
                            : std::make_shared<ephemeris::PlanetaryEphemeris>();
    const Eigen::Vector3d sun_pos_bary_au = stm::integration_position_au(
        actual_ephem->getSunBarycentricPosition(t).to_eigen_si(),
        propagator_->settings());
    for (const auto& planet : stm::PLANET_PARTIALS) {
        if (!(propagator_->settings().*planet.is_enabled)) continue;
        const Eigen::Vector3d r_planet_helio =
            stm::integration_position_au(actual_ephem->getProvider()
                                             ->getPosition(planet.body, t)
                                             .to_eigen_si(),
                                         propagator_->settings()) -
            sun_pos_bary_au;
        A.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(SPACE_DIMENSIONS, 0) +=
            compute_acceleration_position_partial(r_ast - r_planet_helio,
                                                  planet.gm_au3_d2);
    }
}

template <typename Frame>
Eigen::Matrix3d StmDynamics<Frame>::compute_acceleration_position_partial(
    const astdyn::Vector3d& r, double mu) const {
    return stm::point_mass_gradient(r, mu);
}

template <typename Frame>
Eigen::Matrix<double, 2, STATE_SIZE>
StateTransitionMatrix<Frame>::compute_observation_partials(
    const physics::CartesianStateTyped<Frame>& state,
    const math::Vector3<core::GCRF, physics::Distance>& observer_pos) const {
    // 1. Must use GCRF for RA/Dec partials
    auto pos_gcrf =
        coordinates::ReferenceFrame::transform_pos<Frame, core::GCRF>(
            state.position, state.epoch);
    // rho = r_obj - r_obs (Heliocentric vectors in GCRF)
    Eigen::Vector3d rho_vec(pos_gcrf.x_si() - observer_pos.x_si(),
                            pos_gcrf.y_si() - observer_pos.y_si(),
                            pos_gcrf.z_si() - observer_pos.z_si());
    // 2. Chain rule: ∂obs/∂x_frame = ∂obs/∂x_gcrf * ∂x_gcrf/∂x_frame
    Eigen::Matrix<double, 2, SPACE_DIMENSIONS> d_radec_d_pos_frame =
        stm::radec_partials_gcrf(rho_vec) *
        stm::rotation_to_gcrf<Frame>(state.epoch);
    Eigen::Matrix<double, 2, STATE_SIZE> partial_radec_state_au;
    // Position partials: [rad/m] * [m/AU] = [rad/AU]
    partial_radec_state_au.block<2, SPACE_DIMENSIONS>(0, 0) =
        d_radec_d_pos_frame * stm::METERS_PER_AU;
    partial_radec_state_au.block<2, SPACE_DIMENSIONS>(0, SPACE_DIMENSIONS)
        .setZero();
    return partial_radec_state_au;
}

// Explicit instantiations
ASTDYN_INSTANTIATE_CLASS(StateTransitionMatrix<core::GCRF>);
ASTDYN_INSTANTIATE_CLASS(StmConfiguration<core::GCRF>);
ASTDYN_INSTANTIATE_CLASS(StmDynamics<core::GCRF>);
ASTDYN_INSTANTIATE_CLASS(StateTransitionMatrix<core::ECLIPJ2000>);
ASTDYN_INSTANTIATE_CLASS(StmConfiguration<core::ECLIPJ2000>);
ASTDYN_INSTANTIATE_CLASS(StmDynamics<core::ECLIPJ2000>);

}  // namespace astdyn::orbit_determination

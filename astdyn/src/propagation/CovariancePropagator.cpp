#include "astdyn/propagation/CovariancePropagator.hpp"
#include "astdyn/core/Dimensions.hpp"

namespace astdyn::propagation {

CovariancePropagator CovariancePropagator::make(
    std::shared_ptr<Propagator> propagator) {
    return CovariancePropagator(std::move(propagator));
}

CovariancePropagator::CovariancePropagator(
    std::shared_ptr<Propagator> propagator)
    : propagator_(std::move(propagator)) {}

namespace {

/// @p state with @p step added to one component.
static Eigen::VectorXd stepped(Eigen::VectorXd state, int component,
                               double step) {
    state[component] += step;
    return state;
}

}  // namespace

Eigen::VectorXd CovariancePropagator::perturbed_finite_difference(
    const physics::CartesianStateAU<core::ECLIPJ2000>& base_au, int component,
    double delta, time::EpochTDB target_epoch) {
    const auto yf_plus = propagator_->integrate_raw_au(
        stepped(base_au.to_eigen(), component, delta), base_au.epoch.mjd(),
        target_epoch.mjd());
    const auto yf_minus = propagator_->integrate_raw_au(
        stepped(base_au.to_eigen(), component, -delta), base_au.epoch.mjd(),
        target_epoch.mjd());

    return (yf_plus - yf_minus) / (2.0 * delta);
}

Matrix6d CovariancePropagator::compute_stm(
    const physics::CartesianStateAU<core::ECLIPJ2000>& initial_au,
    time::EpochTDB target_epoch) {
    Matrix6d stm;

    for (int j = 0; j < SPACE_DIMENSIONS; ++j)
        stm.col(j) = perturbed_finite_difference(initial_au, j, DELTA_POS_AU,
                                                 target_epoch);

    for (int j = SPACE_DIMENSIONS; j < STATE_SIZE; ++j)
        stm.col(j) = perturbed_finite_difference(initial_au, j, DELTA_VEL_AUD,
                                                 target_epoch);

    return stm;
}

CovariancePropagator::Result CovariancePropagator::propagate_with_covariance(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& initial_state,
    const physics::CovarianceMatrixAU<core::ECLIPJ2000>& initial_covariance,
    time::EpochTDB target_epoch,
    const physics::CovarianceMatrixAU<core::ECLIPJ2000>& process_noise) {
    const auto initial_au =
        physics::CartesianStateAU<core::ECLIPJ2000>::from_si(initial_state);
    const Matrix6d stm = compute_stm(initial_au, target_epoch);

    const Eigen::VectorXd yf_au = propagator_->integrate_raw_au(
        initial_au.to_eigen(), initial_state.epoch.mjd(), target_epoch.mjd());
    return Result{
        .mean_state = physics::CartesianStateAU<core::ECLIPJ2000>::from_eigen(
                          yf_au, target_epoch, initial_au.gm)
                          .to_si(),
        .covariance = physics::CovarianceMatrixAU<core::ECLIPJ2000>(
            Matrix6d(stm * initial_covariance.matrix() * stm.transpose() +
                     process_noise.matrix()))};
}

}  // namespace astdyn::propagation

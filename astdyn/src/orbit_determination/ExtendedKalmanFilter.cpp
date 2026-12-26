/**
 * @file ExtendedKalmanFilter.cpp
 * @brief Recursive orbit estimation using EKF.
 */

#include "astdyn/orbit_determination/ExtendedKalmanFilter.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/core/Dimensions.hpp"
#include <Eigen/Dense>
#include <cmath>

namespace astdyn::orbit_determination {

ExtendedKalmanFilter::ExtendedKalmanFilter(
    std::shared_ptr<propagation::Propagator> propagator,
    const Settings& settings)
    : propagator_(propagator), stm_engine_(propagator), settings_(settings) {
    residual_calc_ = std::make_unique<ResidualCalculator<core::GCRF>>(
        propagator->get_ephemeris(), propagator);
}

namespace {

using StateVector = Eigen::Matrix<double, STATE_SIZE, 1>;
using ObservationPartials = Eigen::Matrix<double, 2, STATE_SIZE>;
using KalmanGain = Eigen::Matrix<double, STATE_SIZE, 2>;

/// Phi is computed in AU/days units by the integrator for stability. Convert
/// to SI (m, m/s) to match the covariance and observation partials.
astdyn::Matrix6d stm_in_si(const astdyn::Matrix6d& phi_au) {
    astdyn::Matrix6d phi_si = phi_au;
    const double au_m = physics::Distance::from_au(1.0).to_m();
    const double aud_ms = physics::Velocity::from_au_d(1.0).to_ms();
    constexpr int N = SPACE_DIMENSIONS;
    phi_si.block<N, N>(0, N) *= (au_m / aud_ms);
    phi_si.block<N, N>(N, 0) *= (aud_ms / au_m);
    return phi_si;
}

/// State and covariance of the filter before an observation.
struct Estimate {
    const physics::CartesianStateTyped<core::GCRF>& state;
    const astdyn::Matrix6d& covariance;
};

/// State and covariance propagated to the observation epoch.
struct Prediction {
    physics::CartesianStateTyped<core::GCRF> state;
    astdyn::Matrix6d covariance;
    time::EpochTDB epoch;
};

Prediction predict(StateTransitionMatrix<core::GCRF>& stm_engine,
                   const Estimate& prior, time::EpochTDB t_obs,
                   const astdyn::Matrix6d& process_noise) {
    auto stm_res = stm_engine.compute(prior.state, t_obs);
    const astdyn::Matrix6d phi_si = stm_in_si(stm_res.phi);
    return {stm_res.final_state,
            phi_si * prior.covariance * phi_si.transpose() + process_noise,
            t_obs};
}

/// R must be consistent with the innovation y: since y[0] = residual_ra =
/// d_ra * cos(dec) (projected), R[0,0] must be (sigma_ra * cos(dec))^2 = 1 /
/// res.weight_ra.
Eigen::Matrix2d observation_noise(const ObservationResidual& res) {
    Eigen::Matrix2d R;
    R << 1.0 / res.weight_ra, 0.0, 0.0, 1.0 / res.weight_dec;
    return R;
}

KalmanGain kalman_gain(const astdyn::Matrix6d& P_pred,
                       const ObservationPartials& H, const Eigen::Matrix2d& R) {
    Eigen::Matrix2d S = H * P_pred * H.transpose() + R;
    return P_pred * H.transpose() * S.ldlt().solve(Eigen::Matrix2d::Identity());
}

/// Predicted state @p x_pred moved by @p dx (SI), at the epoch @p t_obs.
physics::CartesianStateTyped<core::GCRF> corrected_state(
    const physics::CartesianStateTyped<core::GCRF>& x_pred,
    const StateVector& dx, time::EpochTDB t_obs) {
    StateVector state_vec = x_pred.to_eigen_si();
    state_vec += dx;
    const Eigen::Vector3d r = state_vec.head<SPACE_DIMENSIONS>();
    const Eigen::Vector3d v = state_vec.tail<SPACE_DIMENSIONS>();
    return physics::CartesianStateTyped<core::GCRF>::from_si(
        t_obs, {r.x(), r.y(), r.z(), v.x(), v.y(), v.z()},
        physics::GravitationalParameter::from_si(x_pred.gm.to_m3_s2()));
}

/// Joseph form, for numerical stability and symmetry.
astdyn::Matrix6d corrected_covariance(const astdyn::Matrix6d& P_pred,
                                      const KalmanGain& K,
                                      const ObservationPartials& H,
                                      const Eigen::Matrix2d& R) {
    auto IKH = astdyn::Matrix6d::Identity() - K * H;
    return IKH * P_pred * IKH.transpose() + K * R * K.transpose();
}

/// Kalman gain and update.
EKFResult corrected_estimate(const Prediction& predicted,
                             const ObservationPartials& H,
                             const ObservationResidual& res) {
    EKFResult result;
    Eigen::Vector2d y;
    y << res.residual_ra.to_rad(), res.residual_dec.to_rad();
    result.innovation = y;
    const Eigen::Matrix2d R = observation_noise(res);
    const KalmanGain K = kalman_gain(predicted.covariance, H, R);
    result.state = corrected_state(predicted.state, (K * y).head<STATE_SIZE>(),
                                   predicted.epoch);
    result.covariance = corrected_covariance(predicted.covariance, K, H, R);
    return result;
}

}  // namespace

EKFResult ExtendedKalmanFilter::update(
    const physics::CartesianStateTyped<core::GCRF>& prev_state,
    const astdyn::Matrix6d& prev_cov,
    const observations::OpticalObservation& obs) {

    // 1. Prediction (Propagate state and covariance): Phi_si P Phi_si^T + Q
    const Prediction predicted =
        predict(stm_engine_, {prev_state, prev_cov}, time::to_tdb(obs.time),
                settings_.process_noise);

    // 2. Innovation y = z - h(x) and partials H [rad/m, rad/(m/s)]
    auto res_res = residual_calc_->compute_residuals({obs}, predicted.state);
    if (res_res.empty()) return EKFResult{};
    auto obs_pos_opt = residual_calc_->get_observer_position(obs);
    if (!obs_pos_opt) return EKFResult{};
    const ObservationPartials H =
        stm_engine_
            .compute_with_partials(predicted.state, predicted.epoch,
                                   *obs_pos_opt)
            .partial_radec;
    return corrected_estimate(predicted, H, res_res[0]);
}

}  // namespace astdyn::orbit_determination

/**
 * @file LeastSquaresRows.cpp
 * @brief Design-matrix rows, weighted residual vectors and state updates of
 *        the least-squares fitter.
 */

#include "LeastSquaresRows.hpp"

#include <cmath>

#include "LeastSquaresConstants.hpp"

namespace astdyn::orbit_determination {

namespace {

using least_squares::MIN_PARTIAL_DISTANCE;

/// Topocentric vector rebuilt from the computed angles and range [m].
struct TopocentricVector {
    double x;
    double y;
    double z;
    double rho2;
    double rho_xy2;
    double cos_dec;
};

TopocentricVector topocentric_vector(const ObservationResidual& res) {
    double cra = std::cos(res.computed_ra.to_rad());
    double sra = std::sin(res.computed_ra.to_rad());
    double cdc = std::cos(res.computed_dec.to_rad());
    double sdc = std::sin(res.computed_dec.to_rad());
    double rho = res.range.to_m();
    TopocentricVector t{
        rho * cdc * cra, rho * cdc * sra, rho * sdc, rho * rho, 0.0, cdc};
    t.rho_xy2 = t.x * t.x + t.y * t.y;
    return t;
}

/// ∂(RA·cos dec)/∂r [rad/m]: the residual is projected, so the partial too.
Eigen::Vector3d ra_partials(const TopocentricVector& t) {
    if (!(t.rho_xy2 > MIN_PARTIAL_DISTANCE)) return Eigen::Vector3d::Zero();
    return Eigen::Vector3d((-t.y / t.rho_xy2) * t.cos_dec,
                           (t.x / t.rho_xy2) * t.cos_dec, 0.0);
}

/// ∂Dec/∂r [rad/m].
Eigen::Vector3d dec_partials(const TopocentricVector& t) {
    double rho_xy = std::sqrt(t.rho_xy2);
    if (!(t.rho2 > MIN_PARTIAL_DISTANCE && rho_xy > MIN_PARTIAL_DISTANCE))
        return Eigen::Vector3d::Zero();
    return Eigen::Vector3d(-t.x * t.z / (t.rho2 * rho_xy),
                           -t.y * t.z / (t.rho2 * rho_xy), rho_xy / t.rho2);
}

// The STM is integrated in [AU, AU/day]; the design matrix is in SI, so the
// cross blocks change their time unit (day -> s).
astdyn::Matrix6d si_stm(const astdyn::Matrix6d& stm) {
    astdyn::Matrix6d phi_si = stm;
    phi_si.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, SPACE_DIMENSIONS) *=
        constants::SECONDS_PER_DAY;
    phi_si.block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(SPACE_DIMENSIONS, 0) /=
        constants::SECONDS_PER_DAY;
    return phi_si;
}

template <typename Unit>
math::Vector3<core::GCRF, Unit> vector_at(
    const Eigen::Vector<double, STATE_SIZE>& state, int first) {
    return math::Vector3<core::GCRF, Unit>::from_si(
        state[first], state[first + 1], state[first + 2]);
}

}  // namespace

DesignRows observation_rows(const ObservationResidual& res,
                            const astdyn::Matrix6d& stm) {
    const TopocentricVector t = topocentric_vector(res);
    DesignRows dRho_dx_state;
    dRho_dx_state.row(0) << ra_partials(t).transpose(), 0, 0, 0;
    dRho_dx_state.row(1) << dec_partials(t).transpose(), 0, 0, 0;
    return dRho_dx_state * si_stm(stm);
}

WeightedResiduals weighted_residuals(
    const std::vector<ObservationResidual>& residuals) {
    int n_obs = residuals.size();
    WeightedResiduals w{Eigen::VectorXd::Zero(2 * n_obs),
                        Eigen::VectorXd::Zero(2 * n_obs)};
    for (int i = 0; i < n_obs; ++i) {
        if (residuals[i].outlier) continue;
        w.values(2 * i) = residuals[i].residual_ra.to_rad();
        w.values(2 * i + 1) = residuals[i].residual_dec.to_rad();
        w.weights(2 * i) = residuals[i].weight_ra;
        w.weights(2 * i + 1) = residuals[i].weight_dec;
    }
    return w;
}

physics::CartesianStateTyped<core::GCRF> shifted_state(
    const physics::CartesianStateTyped<core::GCRF>& state,
    const Eigen::Vector<double, STATE_SIZE>& step) {
    Eigen::Vector<double, STATE_SIZE> shifted = state.to_eigen_si();
    shifted += step;
    return physics::CartesianStateTyped<core::GCRF>::from_si(
        state.epoch, vector_at<physics::Distance>(shifted, 0),
        vector_at<physics::Velocity>(shifted, SPACE_DIMENSIONS),
        physics::GravitationalParameter::from_si(state.gm.to_m3_s2()));
}

}  // namespace astdyn::orbit_determination

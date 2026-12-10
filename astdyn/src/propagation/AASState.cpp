/**
 * @file AASState.cpp
 * @brief Canonical state of an AAS integration and its compensated sums.
 */
#include "AASState.hpp"

#include "astdyn/core/Dimensions.hpp"

namespace astdyn::propagation::aas {

namespace {

constexpr int D = SPACE_DIMENSIONS;
using RowMajorMap = Eigen::Map<
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>;

/// The matrix stored row by row after the state, or empty when y0 holds
/// only the state.
Eigen::MatrixXd phi_from_state(const Eigen::VectorXd& y0,
                               std::size_t n_bodies) {
    const std::size_t n6 = n_bodies * STATE_SIZE;
    const auto phi_size = static_cast<Eigen::Index>(n6 + n6 * n6);
    if (y0.size() != phi_size) return {};
    Eigen::MatrixXd phi(n6, n6);
    for (std::size_t i = 0; i < n6 * n6; ++i)
        phi(i / n6, i % n6) = y0[static_cast<Eigen::Index>(n6 + i)];
    return phi;
}

Eigen::VectorXd state_with_phi(const Walk& walk, std::size_t n_bodies) {
    const std::size_t n6 = n_bodies * STATE_SIZE;
    Eigen::VectorXd y(n6 + n6 * n6);
    y.head(n_bodies * D) = walk.q;
    y.segment(n_bodies * D, n_bodies * D) = walk.p;
    // Row by row, as it was read and as StateTransitionMatrix reads it.
    RowMajorMap(y.data() + n6, n6, n6) = walk.phi;
    return y;
}

}  // namespace

Walk walk_from_state(double t0, const Eigen::VectorXd& y0,
                     std::size_t n_bodies) {
    Walk walk{t0, Eigen::VectorXd(n_bodies * D), Eigen::VectorXd(n_bodies * D),
              phi_from_state(y0, n_bodies)};
    for (std::size_t i = 0; i < n_bodies; ++i) {
        walk.q.segment<D>(i * D) = y0.segment<D>(i * STATE_SIZE);
        walk.p.segment<D>(i * D) = y0.segment<D>(i * STATE_SIZE + D);
    }
    return walk;
}

Eigen::VectorXd state_of(const Walk& walk, std::size_t n_bodies) {
    if (walk.phi.size() > 0) return state_with_phi(walk, n_bodies);
    return join_state(walk.q, walk.p, n_bodies);
}

Eigen::VectorXd join_state(const Eigen::VectorXd& q, const Eigen::VectorXd& p,
                           std::size_t n_bodies) {
    Eigen::VectorXd y(n_bodies * STATE_SIZE);
    for (std::size_t i = 0; i < n_bodies; ++i) {
        y.segment<D>(i * STATE_SIZE) = q.segment<D>(i * D);
        y.segment<D>(i * STATE_SIZE + D) = p.segment<D>(i * D);
    }
    return y;
}

void reset_compensation(AASCompensation& compensation, Eigen::Index n) {
    compensation.q = Eigen::VectorXd::Zero(n);
    compensation.p = Eigen::VectorXd::Zero(n);
    compensation.t = 0.0;
}

void compensated_add(Eigen::VectorXd& x, Eigen::VectorXd& c,
                     const Eigen::VectorXd& delta) {
    const Eigen::VectorXd y = delta - c;
    const Eigen::VectorXd sum = x + y;
    c = (sum - x) - y;
    x = sum;
}

void advance_time(AASCompensation& compensation, double& t, double dt) {
    const double y = dt - compensation.t;
    const double sum = t + y;
    compensation.t = (sum - t) - y;
    t = sum;
}

}  // namespace astdyn::propagation::aas

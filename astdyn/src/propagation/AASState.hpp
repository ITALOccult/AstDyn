/**
 * @file AASState.hpp
 * @brief Canonical state of an AAS integration and its compensated sums.
 */
#ifndef ASTDYN_SRC_PROPAGATION_AAS_STATE_HPP
#define ASTDYN_SRC_PROPAGATION_AAS_STATE_HPP

#include "astdyn/propagation/AASIntegrator.hpp"

namespace astdyn::propagation::aas {

/// Time, positions q, velocities p and (when carried) the state transition
/// matrix of all bodies.
struct Walk {
    double t;
    Eigen::VectorXd q;
    Eigen::VectorXd p;
    Eigen::MatrixXd phi;  ///< empty when the state carries no matrix
};

/// Walk at @p t0 from the state vector (bodies interleaved as r, v; the
/// matrix, when present, after them).
Walk walk_from_state(double t0, const Eigen::VectorXd& y0,
                     std::size_t n_bodies);

/// State vector of @p walk: r, v per body; with a matrix, all q, all p and
/// the matrix row by row.
Eigen::VectorXd state_of(const Walk& walk, std::size_t n_bodies);

/// Interleaved state vector r_i, v_i of @p q and @p p.
Eigen::VectorXd join_state(const Eigen::VectorXd& q, const Eigen::VectorXd& p,
                           std::size_t n_bodies);

/// Zero compensation for @p n coordinates.
void reset_compensation(AASCompensation& compensation, Eigen::Index n);

/// x += delta with Kahan compensation c.
void compensated_add(Eigen::VectorXd& x, Eigen::VectorXd& c,
                     const Eigen::VectorXd& delta);

/// t += dt with the compensation of the time.
void advance_time(AASCompensation& compensation, double& t, double dt);

}  // namespace astdyn::propagation::aas

#endif  // ASTDYN_SRC_PROPAGATION_AAS_STATE_HPP

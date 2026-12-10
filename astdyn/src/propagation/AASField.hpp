/**
 * @file AASField.hpp
 * @brief Curvature of the central field and the step sizes of AAS.
 */
#ifndef ASTDYN_SRC_PROPAGATION_AAS_FIELD_HPP
#define ASTDYN_SRC_PROPAGATION_AAS_FIELD_HPP

#include "astdyn/propagation/AASIntegrator.hpp"

namespace astdyn::propagation::aas {

/// Largest spectral radius of the body Hessians (Kepler, J2 on body 0).
double force_gradient(const Eigen::VectorXd& q, const AASCentralField& field);

/// Keplerian Hessian of the primary at the body position @p q_body.
Eigen::Matrix3d primary_hessian(const Eigen::VectorXd& q_body, double gm);

/// Sundman step of the state q: precision / sqrt(spectral radius of the
/// central potential Hessian), capped at 1/20 of the local Keplerian period.
double sundman_step(const Eigen::VectorXd& q, const AASSettings& settings);

/// Step from the start state, symmetrized with the harmonic mean of the
/// Sundman steps at q and at q + p g (Preto & Tremaine 1999), at most
/// @p target_dt; the fixed step when one is set.
double estimate_step_size(const Eigen::VectorXd& q, const Eigen::VectorXd& p,
                          double target_dt, const AASSettings& settings);

}  // namespace astdyn::propagation::aas

#endif  // ASTDYN_SRC_PROPAGATION_AAS_FIELD_HPP

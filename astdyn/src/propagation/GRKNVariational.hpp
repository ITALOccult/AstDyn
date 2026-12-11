/**
 * @file GRKNVariational.hpp
 * @brief State transition matrix of the GRKN integrator: the variational
 *        equations dr'' = H(r) dr with the central-body Hessian.
 */
#ifndef ASTDYN_SRC_PROPAGATION_GRKN_VARIATIONAL_HPP
#define ASTDYN_SRC_PROPAGATION_GRKN_VARIATIONAL_HPP

#include "GRKNStep.hpp"

namespace astdyn::propagation::grkn {

/// Hessian of the Keplerian (and J2, when set) potential at @p q.
Mat3 potential_hessian(const Vec3& q, const GRKNCentralBody& body);

/// Advances @p phi over @p step with the Nystrom formulas applied to the
/// variational equations.
void propagate_stm(Mat66& phi, const TakenStep& step,
                   const GRKNCentralBody& body);

/// The step with f given the 42-component state at each stage: the matrix
/// rows go through the same Nystrom stages as position and velocity, and
/// f's matrix rows (A Phi) are their accelerations.
StepPair rkn_step_with_matrix(const DerivativeFunction& f, double t,
                              const Orbit& orbit, double h);

/// Advances @p phi over the step of length @p h with the matrix stage
/// accelerations of @p pair (order 6 weights, as the state).
void advance_matrix(Mat66& phi, double h, const StepPair& pair);

}  // namespace astdyn::propagation::grkn

#endif  // ASTDYN_SRC_PROPAGATION_GRKN_VARIATIONAL_HPP

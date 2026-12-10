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

}  // namespace astdyn::propagation::grkn

#endif  // ASTDYN_SRC_PROPAGATION_GRKN_VARIATIONAL_HPP

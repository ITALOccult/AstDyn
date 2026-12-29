/**
 * @file FormalFloor.hpp
 * @brief The formal covariance as the smallest one a fit can claim.
 *
 * With 10-25 groups the spread of the solutions that leave one out can be
 * small by chance: on (294003) 8 km across the track where JPL has 29. The
 * formal covariance is what the stated sigmas alone allow, so no direction
 * goes below it. On 141 observed occultations the floor brings the errors
 * within 1 and 2 sigma along the track closer to what is expected, with and
 * without Gaia.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_FORMAL_FLOOR_HPP
#define ASTDYN_ORBIT_DETERMINATION_FORMAL_FLOOR_HPP

#include <Eigen/Dense>

#include "astdyn/orbit_determination/JackknifeCovariance.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// The factors that give @p normal a unit diagonal: positions, velocities
/// and A2 differ by many orders of magnitude.
inline Eigen::VectorXd unit_scale_of(const Eigen::MatrixXd& normal) {
    return normal.diagonal().cwiseSqrt().cwiseInverse();
}

/// Cholesky factorisation of @p normal scaled to a unit diagonal.
inline Eigen::LLT<Eigen::MatrixXd> scaled_cholesky(
    const Eigen::MatrixXd& normal) {
    const Eigen::VectorXd scale = unit_scale_of(normal);
    return Eigen::LLT<Eigen::MatrixXd>(scale.asDiagonal() * normal *
                                       scale.asDiagonal());
}

/// True when @p normal determines every parameter.
inline bool is_well_determined(const Eigen::MatrixXd& normal) {
    return normal.allFinite() && normal.diagonal().minCoeff() > 0.0 &&
           scaled_cholesky(normal).info() == Eigen::Success;
}

/// Upper triangular T with T T^T the inverse of @p normal.
inline Eigen::MatrixXd whitening_of(const Eigen::MatrixXd& normal) {
    const Eigen::MatrixXd lower = scaled_cholesky(normal).matrixL();
    const Eigen::MatrixXd inverse =
        lower.triangularView<Eigen::Lower>().solve(
            Eigen::MatrixXd::Identity(normal.rows(), normal.cols()));
    return unit_scale_of(normal).asDiagonal() * inverse.transpose();
}

/// @p spread with no direction below the formal covariance (the identity).
inline Eigen::MatrixXd raised_to_formal(const Eigen::MatrixXd& spread) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> modes(spread);
    return modes.eigenvectors() *
           modes.eigenvalues().cwiseMax(1.0).asDiagonal() *
           modes.eigenvectors().transpose();
}

/// @p covariance with no direction below the inverse of @p normal; as it is
/// when @p normal leaves a parameter free and has no inverse.
inline Eigen::MatrixXd floored_at_formal(const Eigen::MatrixXd& covariance,
                                         const Eigen::MatrixXd& normal) {
    if (!is_well_determined(normal)) return covariance;
    const Eigen::MatrixXd whitening = whitening_of(normal);
    const auto upper = whitening.triangularView<Eigen::Upper>();
    const Eigen::MatrixXd half = upper.solve(covariance);
    const Eigen::MatrixXd spread = upper.solve(half.transpose());
    return whitening * raised_to_formal(spread) * whitening.transpose();
}

/// Jackknife covariance with the formal one as floor; the formal one with
/// fewer than @p min_groups groups.
inline Eigen::MatrixXd floored_jackknife_covariance(
    const DesignMatrix& dm, const NormalOf& normal_of,
    int min_groups = group_weighting::MIN_JACKKNIFE_GROUPS) {
    const Eigen::MatrixXd covariance =
        jackknife_covariance(dm, normal_of, min_groups);
    if (static_cast<int>(jackknife_groups_of(dm).size()) < min_groups)
        return covariance;
    return floored_at_formal(covariance, normal_of(dm).matrix);
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_FORMAL_FLOOR_HPP

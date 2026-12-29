/**
 * @file ClusterCovariance.hpp
 * @brief Covariance of the solution from the residuals of each group of
 *        observations, never below the formal one (CR2).
 *
 * The jackknife fails at both ends. When one group carries almost all the
 * information on a direction, leaving it out moves the solution without
 * bound: on (16913) one Gaia group gives an ellipse of 49 mas where JPL has
 * 1. With 10-25 groups the spread can be small by chance: on (294003) 8 km
 * across the track where JPL has 29. The bias-reduced estimate of Bell and
 * McCaffrey (2002) weighs the residuals of a group by its leverage without
 * removing it, and the formal covariance is the floor in every direction.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_CLUSTER_COVARIANCE_HPP
#define ASTDYN_ORBIT_DETERMINATION_CLUSTER_COVARIANCE_HPP

#include <Eigen/Dense>

#include "astdyn/orbit_determination/JackknifeCovariance.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// What a group adds to the normal equations, in the coordinates where the
/// formal covariance is the identity.
struct GroupShare {
    Eigen::MatrixXd leverage;  ///< its part of the normal matrix
    Eigen::VectorXd score;     ///< its part of the right-hand side
};

/// T with T T^T the inverse of @p normal. The parameters are scaled first:
/// positions, velocities and A2 differ by many orders of magnitude.
inline Eigen::MatrixXd whitening_of(const Eigen::MatrixXd& normal) {
    const Eigen::VectorXd scale =
        normal.diagonal().cwiseSqrt().cwiseInverse();
    const Eigen::MatrixXd scaled =
        scale.asDiagonal() * normal * scale.asDiagonal();
    const Eigen::MatrixXd lower = scaled.llt().matrixL();
    const Eigen::MatrixXd inverse =
        lower.triangularView<Eigen::Lower>().solve(
            Eigen::MatrixXd::Identity(normal.rows(), normal.cols()));
    return scale.asDiagonal() * inverse.transpose();
}

/// @p dm with weight only on the rows of @p group.
inline DesignMatrix only_group(const DesignMatrix& dm, int group) {
    constexpr int EQUATIONS = group_weighting::EQUATIONS_PER_OBSERVATION;
    DesignMatrix part = dm;
    for (size_t i = 0; i < dm.groups.size(); ++i)
        if (dm.groups[i] != group)
            part.weights.segment<EQUATIONS>(EQUATIONS * i).setZero();
    return part;
}

/// The share of @p group in the fit whose residuals are the @p after.b. The
/// normal equations come from @p normal_of, which knows the correlations
/// inside a night; what they hold without observations is the prior.
inline GroupShare group_share(const DesignMatrix& after, int group,
                              const NormalOf& normal_of,
                              const Eigen::MatrixXd& whitening) {
    DesignMatrix nothing = after;
    nothing.weights.setZero();
    const NormalSystem prior = normal_of(nothing);
    const NormalSystem part = normal_of(only_group(after, group));
    return {whitening.transpose() * (part.matrix - prior.matrix) * whitening,
            whitening.transpose() * (part.rhs - prior.rhs)};
}

/// (I - H)^(-1/2) times the score: the residuals of a group that pulls the
/// solution towards itself are smaller than its errors.
inline Eigen::VectorXd corrected_score(const GroupShare& share) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> modes(share.leverage);
    const Eigen::ArrayXd free_part =
        (1.0 - modes.eigenvalues().array())
            .max(group_weighting::MIN_FREE_FRACTION);
    return modes.eigenvectors() *
           (free_part.rsqrt() *
            (modes.eigenvectors().transpose() * share.score).array())
               .matrix();
}

/// @p spread with no direction below the formal covariance (the identity).
inline Eigen::MatrixXd raised_to_formal(const Eigen::MatrixXd& spread) {
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> modes(spread);
    return modes.eigenvectors() *
           modes.eigenvalues().cwiseMax(1.0).asDiagonal() *
           modes.eigenvectors().transpose();
}

/// Sum over the groups of the outer products of their corrected scores.
inline Eigen::MatrixXd cluster_spread(const DesignMatrix& after,
                                      const NormalOf& normal_of,
                                      const Eigen::MatrixXd& whitening) {
    Eigen::MatrixXd spread =
        Eigen::MatrixXd::Zero(whitening.cols(), whitening.cols());
    for (const int group : jackknife_groups_of(after)) {
        const Eigen::VectorXd score =
            corrected_score(group_share(after, group, normal_of, whitening));
        spread += score * score.transpose();
    }
    return spread;
}

/// CR2 covariance of the parameters with the formal one as floor; the
/// formal one with fewer than @p min_groups groups.
inline Eigen::MatrixXd cluster_covariance(
    const DesignMatrix& dm, const NormalOf& normal_of,
    int min_groups = group_weighting::MIN_JACKKNIFE_GROUPS) {
    if (static_cast<int>(jackknife_groups_of(dm).size()) < min_groups)
        return normal_of(dm).matrix.inverse();
    const Eigen::MatrixXd whitening = whitening_of(normal_of(dm).matrix);
    DesignMatrix after = dm;
    after.b -= dm.A * normal_solution(dm, normal_of);
    return whitening *
           raised_to_formal(cluster_spread(after, normal_of, whitening)) *
           whitening.transpose();
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_CLUSTER_COVARIANCE_HPP

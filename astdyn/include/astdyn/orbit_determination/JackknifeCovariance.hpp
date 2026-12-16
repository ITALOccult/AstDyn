/**
 * @file JackknifeCovariance.hpp
 * @brief Covariance of the solution from the spread of the solutions that
 *        leave out one group of observations at a time.
 *
 * The formal covariance (A^T W A)^-1 holds when the errors are independent
 * with the stated sigmas. Errors shared by a station in a year, or by a
 * TESS sector, leave it too small: on (519) the track moves by 27 km
 * without the 2017 observations of T05, with a formal sigma of 16 km.
 * Leaving out each group in turn, with the normal equations of the others
 * (the solution is linear around the converged one), measures how much the
 * solution depends on any one of them (Efron 1982, delete-a-group).
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_JACKKNIFE_COVARIANCE_HPP
#define ASTDYN_ORBIT_DETERMINATION_JACKKNIFE_COVARIANCE_HPP

#include <Eigen/Dense>
#include <functional>
#include <set>
#include <vector>

#include "astdyn/orbit_determination/BlockNormalEquations.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorDesign.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// The normal equations of a design matrix, as the fit forms them.
using NormalOf = std::function<NormalSystem(const DesignMatrix&)>;

/// The groups present in @p dm (the ungrouped rows are not one).
inline std::set<int> jackknife_groups_of(const DesignMatrix& dm) {
    std::set<int> groups;
    for (const int group : dm.groups)
        if (group >= 0) groups.insert(group);
    return groups;
}

/// @p dm with no weight on the rows of @p group.
inline DesignMatrix without_group(const DesignMatrix& dm, int group) {
    DesignMatrix rest = dm;
    for (size_t i = 0; i < dm.groups.size(); ++i) {
        if (dm.groups[i] != group) continue;
        rest.weights.segment<group_weighting::EQUATIONS_PER_OBSERVATION>(
            group_weighting::EQUATIONS_PER_OBSERVATION * i).setZero();
    }
    return rest;
}

/// Solution of the normal equations of @p dm.
inline Eigen::VectorXd normal_solution(const DesignMatrix& dm,
                                       const NormalOf& normal_of) {
    const NormalSystem normal = normal_of(dm);
    return normal.matrix.ldlt().solve(normal.rhs);
}

/// (M-1)/M times the sum of the outer products of the deviations of the
/// @p shifts from their mean.
inline Eigen::MatrixXd jackknife_spread(
    const std::vector<Eigen::VectorXd>& shifts) {
    const double count = static_cast<double>(shifts.size());
    Eigen::VectorXd mean = Eigen::VectorXd::Zero(shifts.front().size());
    for (const auto& shift : shifts) mean += shift / count;
    Eigen::MatrixXd spread = Eigen::MatrixXd::Zero(mean.size(), mean.size());
    for (const auto& shift : shifts)
        spread += (shift - mean) * (shift - mean).transpose();
    return spread * ((count - 1.0) / count);
}

/// Jackknife covariance of the parameters; the formal one, the inverse of
/// the normal matrix, with fewer than MIN_JACKKNIFE_GROUPS groups.
inline Eigen::MatrixXd jackknife_covariance(const DesignMatrix& dm,
                                            const NormalOf& normal_of) {
    const auto groups = jackknife_groups_of(dm);
    if (static_cast<int>(groups.size()) <
        group_weighting::MIN_JACKKNIFE_GROUPS)
        return normal_of(dm).matrix.inverse();
    const Eigen::VectorXd all = normal_solution(dm, normal_of);
    std::vector<Eigen::VectorXd> shifts;
    for (const int group : groups)
        shifts.push_back(normal_solution(without_group(dm, group), normal_of) -
                         all);
    return jackknife_spread(shifts);
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_JACKKNIFE_COVARIANCE_HPP

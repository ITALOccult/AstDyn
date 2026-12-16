/**
 * @file DifferentialCorrectorDesign.hpp
 * @brief Design matrix and normal equations of the differential corrector.
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_DESIGN_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_DESIGN_HPP

#include <Eigen/Dense>
#include <cstddef>
#include <vector>

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// Weighted least-squares system of the accepted observations.
struct DesignMatrix {
    Eigen::MatrixXd A;
    Eigen::VectorXd b;
    Eigen::VectorXd weights;
    std::vector<size_t> valid_indices;
    /// correlation_block of each accepted observation (-1: none).
    std::vector<int> blocks;
    /// jackknife_group of each accepted observation (-1: none).
    std::vector<int> groups;
};

/// RA and Dec rows of one observation, whitened when it has a covariance.
struct DesignRows {
    Eigen::Matrix<double, 2, STATE_SIZE> rows;
    Eigen::Vector2d residual;
    Eigen::Vector2d weight;
};

/// Indices of the residuals not flagged as outliers.
inline std::vector<size_t> valid_indices_of(
    const std::vector<ObservationResidual>& res) {
    std::vector<size_t> indices;
    for (size_t i = 0; i < res.size(); ++i)
        if (!res[i].outlier) indices.push_back(i);
    return indices;
}

/// Two rows per accepted observation, one column per fitted parameter.
inline void resize_design(DesignMatrix& dm, int parameters = STATE_SIZE) {
    const int n = dm.valid_indices.size();
    dm.A.setZero(2 * n, parameters);
    dm.b.resize(2 * n);
    dm.weights.resize(2 * n);
}

/// Rows of one observation from its partials: ∂(RA,Dec)/∂x · Φ.
template <typename Partials>
DesignRows design_rows(const Partials& partials, const ObservationResidual& r,
                       const observations::OpticalObservation& observation) {
    DesignRows d{
        partials.partial_radec * partials.phi,
        Eigen::Vector2d(r.residual_ra.to_rad(), r.residual_dec.to_rad()),
        Eigen::Vector2d(r.weight_ra, r.weight_dec)};
    if (const auto whitening = whitening_matrix(observation)) {
        d.rows = *whitening * d.rows;
        d.residual = *whitening * d.residual;
        d.weight = Eigen::Vector2d::Ones();
    }
    return d;
}

/// Writes the rows of the @p i-th accepted observation.
inline void place_rows(DesignMatrix& dm, int i, const DesignRows& d) {
    dm.A.template block<2, STATE_SIZE>(2 * i, 0) = d.rows;
    dm.b.template segment<2>(2 * i) = d.residual;
    dm.weights.template segment<2>(2 * i) = d.weight;
}

/// Weighted least-squares correction.
inline Eigen::VectorXd solve_normal_equations(const DesignMatrix& dm) {
    Eigen::MatrixXd AtW = dm.A.transpose() * dm.weights.asDiagonal();
    return (AtW * dm.A).ldlt().solve(AtW * dm.b);
}

/// Covariance: inverse of the weighted normal matrix.
inline astdyn::Matrix6d normal_covariance(const DesignMatrix& dm) {
    Eigen::MatrixXd AtW = dm.A.transpose() * dm.weights.asDiagonal();
    return (AtW * dm.A).inverse();
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_DESIGN_HPP

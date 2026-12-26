/**
 * @file BlockNormalEquations.hpp
 * @brief Normal equations of the group weighting: errors shared inside a
 *        block, sector biases fitted with the orbit, Carpino's rejection.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_BLOCK_NORMAL_EQUATIONS_HPP
#define ASTDYN_ORBIT_DETERMINATION_BLOCK_NORMAL_EQUATIONS_HPP

#include <Eigen/Dense>
#include <cmath>
#include <map>
#include <vector>

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/observations/GaiaSSOConstants.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorDesign.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// Normal matrix and right-hand side of the weighted least squares.
struct NormalSystem {
    Eigen::MatrixXd matrix;
    Eigen::VectorXd rhs;
};

/// Sums over the rows of one block in one coordinate.
struct BlockSums {
    Eigen::VectorXd weighted_rows;
    double weighted_residual = 0.0;
    double weight = 0.0;
};

/// The six elements, RA and Dec of each biased sector, then the fitted
/// non-gravitational A_k.
inline int parameter_count(const DifferentialCorrectorSettings& settings) {
    return STATE_SIZE +
           group_weighting::BIAS_PARAMETERS_PER_GROUP * settings.bias_groups +
           static_cast<int>(settings.nongrav_parameters.size());
}

/// The bias of a sector adds to its O-C as it is: unit columns, whitened
/// like the rows of the observation.
inline void place_bias_columns(DesignMatrix& dm, int i,
                               const observations::OpticalObservation& obs) {
    if (obs.bias_group < 0) return;
    const int column = STATE_SIZE + group_weighting::BIAS_PARAMETERS_PER_GROUP *
                                        obs.bias_group;
    dm.A.block<2, 2>(2 * i, column) =
        whitening_matrix(obs).value_or(Eigen::Matrix2d::Identity());
}

/// Sums of the rows of each block, coordinate 0 (RA) or 1 (Dec).
inline std::map<int, BlockSums> block_sums(const DesignMatrix& dm,
                                           int coordinate) {
    std::map<int, BlockSums> sums;
    for (int i = 0; i < static_cast<int>(dm.blocks.size()); ++i) {
        if (dm.blocks[i] < 0) continue;
        const int row = 2 * i + coordinate;
        auto& block = sums[dm.blocks[i]];
        if (block.weighted_rows.size() == 0)
            block.weighted_rows = Eigen::VectorXd::Zero(dm.A.cols());
        block.weighted_rows += dm.weights(row) * dm.A.row(row).transpose();
        block.weighted_residual += dm.weights(row) * dm.b(row);
        block.weight += dm.weights(row);
    }
    return sums;
}

/// Sherman-Morrison: (D + b^2 1 1^T)^-1 = D^-1 - c D^-1 1 1^T D^-1 with
/// c = b^2 / (1 + b^2 1^T D^-1 1), so a block costs one rank-one update.
inline void remove_shared_error(NormalSystem& normal, const BlockSums& block,
                                double shared_variance_rad2) {
    if (shared_variance_rad2 <= 0.0 || block.weight <= 0.0) return;
    const double c =
        shared_variance_rad2 / (1.0 + shared_variance_rad2 * block.weight);
    normal.matrix -= c * block.weighted_rows * block.weighted_rows.transpose();
    normal.rhs -= c * block.weighted_rows * block.weighted_residual;
}

/// A^T C^-1 A and A^T C^-1 b, C block-diagonal with the shared variances.
inline NormalSystem normal_system(
    const DesignMatrix& dm, const std::vector<BlockVariance>& variances) {
    const Eigen::MatrixXd AtW = dm.A.transpose() * dm.weights.asDiagonal();
    NormalSystem normal{AtW * dm.A, AtW * dm.b};
    if (variances.empty()) return normal;
    for (const auto& [block, sums] : block_sums(dm, 0))
        remove_shared_error(normal, sums, variances.at(block).ra_rad2);
    for (const auto& [block, sums] : block_sums(dm, 1))
        remove_shared_error(normal, sums, variances.at(block).dec_rad2);
    return normal;
}

/// Zero-mean prior of sigma BIAS_PRIOR_SIGMA_ARCSEC on every sector bias.
/// The fit solves for the step from the current bias @p bias_rad, so the
/// prior pulls the step towards -bias.
inline void add_bias_prior(NormalSystem& normal,
                           const Eigen::VectorXd& bias_rad) {
    const double sigma_rad =
        group_weighting::BIAS_PRIOR_SIGMA_ARCSEC * constants::ARCSEC_TO_RAD;
    const double weight = 1.0 / (sigma_rad * sigma_rad);
    for (int k = 0; k < bias_rad.size(); ++k) {
        normal.matrix(STATE_SIZE + k, STATE_SIZE + k) += weight;
        normal.rhs(STATE_SIZE + k) -= weight * bias_rad(k);
    }
}

/// The residual with the bias of its sector taken out [rad]. The sector
/// observations (TESS) carry no RA-Dec covariance, so the plain weights
/// normalise it.
inline void remove_bias(ObservationResidual& residual,
                        const Eigen::Vector2d& bias_rad) {
    residual.residual_ra = astrometry::Angle::from_rad(
        residual.residual_ra.to_rad() - bias_rad.x());
    residual.residual_dec = astrometry::Angle::from_rad(
        residual.residual_dec.to_rad() - bias_rad.y());
    residual.normalized_ra =
        residual.residual_ra.to_rad() * std::sqrt(residual.weight_ra);
    residual.normalized_dec =
        residual.residual_dec.to_rad() * std::sqrt(residual.weight_dec);
    residual.chi_squared = residual.normalized_ra * residual.normalized_ra +
                           residual.normalized_dec * residual.normalized_dec;
}

/// Every residual of a biased sector without the current bias estimate.
inline void remove_sector_biases(
    std::vector<ObservationResidual>& residuals,
    const std::vector<observations::OpticalObservation>& observations,
    const Eigen::VectorXd& bias_rad) {
    for (size_t i = 0; i < residuals.size(); ++i) {
        const int group = observations[i].bias_group;
        if (group < 0 || bias_rad.size() == 0) continue;
        remove_bias(residuals[i], bias_rad.segment<2>(
            group_weighting::BIAS_PARAMETERS_PER_GROUP * group));
    }
}

/// Whether the Carpino rejection may set the Gaia FPR observations aside.
enum class GaiaFprRejection { ALLOWED, EXEMPT };

/// The treatment that carpino_keeps_gaia_fpr of the settings asks for.
inline GaiaFprRejection gaia_fpr_rejection(
    const DifferentialCorrectorSettings& settings) {
    return settings.carpino_keeps_gaia_fpr ? GaiaFprRejection::EXEMPT
                                           : GaiaFprRejection::ALLOWED;
}

/// Chi-square over which an observation is an outlier: CARPINO_REJECT_CHI2,
/// or CARPINO_RECOVER_CHI2 for one that already was.
inline double carpino_limit(const ObservationResidual& previous) {
    return previous.outlier ? group_weighting::CARPINO_RECOVER_CHI2
                            : group_weighting::CARPINO_REJECT_CHI2;
}

/// Carpino et al. (2003): reject over CARPINO_REJECT_CHI2, take back a
/// rejected observation under CARPINO_RECOVER_CHI2; the gap between the
/// two keeps an observation from flipping at every iteration. The Gaia FPR
/// observations are never rejected when they are EXEMPT.
inline void flag_carpino_outliers(
    std::vector<ObservationResidual>& residuals,
    const std::vector<ObservationResidual>& previous,
    GaiaFprRejection gaia_fpr) {
    const bool has_previous = previous.size() == residuals.size();
    for (size_t i = 0; i < residuals.size(); ++i) {
        const double limit = has_previous
                                 ? carpino_limit(previous[i])
                                 : group_weighting::CARPINO_REJECT_CHI2;
        const bool is_exempt =
            gaia_fpr == GaiaFprRejection::EXEMPT &&
            residuals[i].observatory_code == observations::GAIA_FPR_STATION;
        residuals[i].outlier = !is_exempt && residuals[i].chi_squared > limit;
    }
}

/// Deprecated form of flag_carpino_outliers with a GaiaFprRejection.
[[deprecated("use GaiaFprRejection; will be removed by 2027-03-01")]]
// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
inline void flag_carpino_outliers(
    std::vector<ObservationResidual>& residuals,
    const std::vector<ObservationResidual>& previous, bool keeps_gaia_fpr) {
    flag_carpino_outliers(
        residuals, previous,
        keeps_gaia_fpr ? GaiaFprRejection::EXEMPT : GaiaFprRejection::ALLOWED);
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_BLOCK_NORMAL_EQUATIONS_HPP

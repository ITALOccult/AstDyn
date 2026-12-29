/**
 * @file DifferentialCorrectorModel.hpp
 * @brief Design matrix, outlier rejection and covariance of a fit in
 *        progress, from the residual model and the state transition matrix.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_MODEL_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_MODEL_HPP

#include <memory>
#include <vector>

#include "astdyn/orbit_determination/BlockNormalEquations.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSteps.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorTrial.hpp"
#include "astdyn/orbit_determination/ClusterCovariance.hpp"
#include "astdyn/orbit_determination/JackknifeCovariance.hpp"
#include "astdyn/orbit_determination/NongravColumns.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// What computes the residuals of a fit and their partial derivatives.
template <typename Frame>
struct FitModel {
    std::shared_ptr<ResidualCalculator<Frame>> residuals;
    std::shared_ptr<StateTransitionMatrix<Frame>> transition;
};

/// Where the design matrix of a fit is computed.
template <typename Frame>
struct DesignPoint {
    const Observations& observations;
    const physics::CartesianStateTyped<Frame>& state;
    const std::vector<ObservationResidual>& residuals;
    const DifferentialCorrectorSettings& settings;
    /// A1, A2, A3 the propagation uses [au/day^2].
    Eigen::Vector3d nongrav_au_d2;
};

/// The point a run is at, with the given residuals.
template <typename Frame>
DesignPoint<Frame> design_point(
    const FitRun<Frame>& run,
    const std::vector<ObservationResidual>& residuals) {
    return {run.observations, run.state, residuals, run.settings,
            run.nongrav_au_d2};
}

/// State transition and observation partials at the @p indices.
template <typename Frame>
auto batch_partials(const FitModel<Frame>& model,
                    const DesignPoint<Frame>& point,
                    const std::vector<size_t>& indices) {
    using ObserverPosition = math::Vector3<core::GCRF, physics::Distance>;
    std::vector<time::EpochTDB> times;
    std::vector<ObserverPosition> positions;
    for (size_t idx : indices) {
        const auto& obs = point.observations[idx];
        times.push_back(astdyn::time::to_tdb(obs.time));
        positions.push_back(
            model.residuals->get_observer_position(obs).value_or(
                ObserverPosition()));
    }
    return model.transition->compute_batch(point.state, times, positions);
}

/// Weighted partials and residuals of the accepted observations.
template <typename Frame>
DesignMatrix build_design_matrix(const FitModel<Frame>& model,
                                 const DesignPoint<Frame>& point) {
    DesignMatrix dm;
    dm.valid_indices = valid_indices_of(point.residuals);
    if (dm.valid_indices.empty()) return dm;
    resize_design(dm, parameter_count(point.settings));
    const auto batch = batch_partials(model, point, dm.valid_indices);
    const Eigen::MatrixXd nongrav = nongrav_partials(
        NongravPoint<ResidualCalculator<Frame>,
                     physics::CartesianStateTyped<Frame>>{
            *model.residuals, point.observations, point.state,
            point.nongrav_au_d2},
        point.settings);
    for (int i = 0; i < static_cast<int>(dm.valid_indices.size()); ++i) {
        const size_t k = dm.valid_indices[i];
        place_rows(
            dm, i,
            design_rows(batch[i], point.residuals[k], point.observations[k]));
        place_bias_columns(dm, i, point.observations[k]);
        place_nongrav_columns(dm, i, {nongrav, k, point.observations[k]});
        place_groups(dm, point.observations[k]);
    }
    return dm;
}

/// Normal equations of some rows, with the prior on the sector biases.
inline auto normal_with_bias_prior(
    const DesignMatrix& rows, const DifferentialCorrectorSettings& settings) {
    auto normal = normal_system(rows, settings.block_variances);
    add_bias_prior(normal,
                   Eigen::VectorXd::Zero(normal.rhs.size() - STATE_SIZE -
                                         nongrav_count(settings)));
    return normal;
}

/// Inverse of the normal matrix, elements first then the biases
/// (empty without accepted observations).
template <typename Frame>
Eigen::MatrixXd parameter_covariance(const FitModel<Frame>& model,
                                     const DesignPoint<Frame>& point) {
    const auto& settings = point.settings;
    auto dm = build_design_matrix(model, point);
    if (dm.valid_indices.empty())
        return Eigen::MatrixXd::Zero(STATE_SIZE, STATE_SIZE);
    const auto normal_of = [&settings](const DesignMatrix& rows) {
        return normal_with_bias_prior(rows, settings);
    };
    if (settings.cluster_covariance)
        return cluster_covariance(dm, normal_of, settings.jackknife_min_groups);
    if (settings.jackknife_covariance)
        return floored_jackknife_covariance(dm, normal_of,
                                            settings.jackknife_min_groups);
    return normal_of(dm).matrix.inverse();
}

// With sector biases the covariance of the elements is the 6x6 corner
// of the full inverse: the biases' uncertainty is carried into it.
/// Writes the covariances of @p run from the inverse normal matrix.
template <typename Frame>
void store_covariance(FitRun<Frame>& run, const Eigen::MatrixXd& inverse) {
    if (inverse.size() == 0) return;
    run.result.covariance = inverse.topLeftCorner<STATE_SIZE, STATE_SIZE>();
    run.result.bias_sigma =
        inverse.diagonal().segment(STATE_SIZE, run.bias.size()).cwiseSqrt();
    const int nongrav = nongrav_count(run.settings);
    if (nongrav > 0)
        run.result.nongrav_covariance =
            state_and_nongrav_covariance(inverse, nongrav);
}

/// From the second iteration on, flag the residuals beyond the
/// current threshold (unless the orbit is still far off).
template <typename Frame>
void apply_outlier_ramp(FitRun<Frame>& run, int iteration,
                        std::vector<ObservationResidual>& residuals) {
    if (!run.settings.reject_outliers) return;
    if (run.settings.carpino_rejection) {
        flag_carpino_outliers(residuals, run.result.residuals,
                              gaia_fpr_rejection(run.settings));
        return;
    }
    auto stats =
        ResidualCalculator<Frame>::compute_statistics(residuals, STATE_SIZE);
    if (iteration > 0 &&
        stats.rms_total.to_arcsec() < MAX_RMS_FOR_OUTLIER_RAMP_ARCSEC) {
        run.outlier_sigma = ramped_outlier_sigma(iteration, run.settings);
        ResidualCalculator<Frame>::identify_outliers(residuals,
                                                     run.outlier_sigma);
    }
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_MODEL_HPP

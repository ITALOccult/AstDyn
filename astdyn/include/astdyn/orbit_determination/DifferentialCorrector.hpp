/**
 * @file DifferentialCorrector.hpp
 * @brief Differential corrector for orbit determination
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_HPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

#include "astdyn/core/IOCConfig.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/BlockNormalEquations.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorDesign.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSteps.hpp"
#include "astdyn/orbit_determination/JackknifeCovariance.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::orbit_determination {

/// Weighted least-squares fit of an orbit to optical observations, with
/// progressive outlier rejection and a line search on the chi-square.
template <typename Frame>
class DifferentialCorrector {
public:
    using State = physics::CartesianStateTyped<Frame>;
    using Observations = differential_correction::Observations;

    DifferentialCorrector(std::shared_ptr<ResidualCalculator<Frame>> rc,
                          std::shared_ptr<StateTransitionMatrix<Frame>> stm)
        : residual_calc_(rc), stm_computer_(stm) {}

    /// Fit @p initial_state to the observations.
    DifferentialCorrectorResult<Frame> fit(
        const Observations& observations, const State& initial_state,
        const DifferentialCorrectorSettings& settings = {}) {
        using namespace differential_correction;
        FitRun<Frame> run{
            sorted_by_time(observations), settings, initial_state,
            std::max(settings.outlier_sigma, settings.outlier_max_sigma),
            INITIAL_PREVIOUS_RMS_ARCSEC};
        run.bias =
            Eigen::VectorXd::Zero(parameter_count(settings) - STATE_SIZE);
        for (int i = 0; i < settings.max_iterations; ++i) {
            run.result.iterations = i + 1;
            if (should_stop_after_iteration(run, i)) break;
        }
        run.result.final_state = run.state;
        run.result.bias = run.bias;
        if (settings.compute_covariance)
            store_covariance(run, compute_covariance_internal(
                                      run.observations, run.state,
                                      run.result.residuals, settings));
        return run.result;
    }

    /// The residual model the corrector fits with.
    std::shared_ptr<ResidualCalculator<Frame>> get_residual_calculator() const {
        return residual_calc_;
    }

private:
    using Run = differential_correction::FitRun<Frame>;
    using DesignMatrix = differential_correction::DesignMatrix;
    using ObserverPosition = math::Vector3<core::GCRF, physics::Distance>;

    /// Epochs and observer positions of the accepted observations.
    struct BatchInputs {
        std::vector<time::EpochTDB> times;
        std::vector<ObserverPosition> positions;
    };

    /// One iteration: residuals, outliers, correction, step. True when
    /// the fit stops.
    bool should_stop_after_iteration(Run& run, int iteration) {
        using namespace differential_correction;
        auto residuals =
            residual_calc_->compute_residuals(run.observations, run.state);
        remove_sector_biases(residuals, run.observations, run.bias);
        apply_outlier_ramp(run, iteration, residuals);
        const auto dm = build_design_matrix(run.observations, run.state,
                                            residuals, run.settings);
        if (dm.valid_indices.empty()) {
            run.result.rejection_reason = "No valid observations remaining";
            return true;
        }
        auto normal = normal_system(dm, run.settings.block_variances);
        add_bias_prior(normal, run.bias);
        const Eigen::VectorXd corr = normal.matrix.ldlt().solve(normal.rhs);
        record_statistics(run.result, residuals);
        if (!has_moved(run, corr)) {
            stop_without_step(run.result, iteration);
            return true;
        }
        return is_converged_after_step(run, corr.head(STATE_SIZE));
    }

    /// From the second iteration on, flag the residuals beyond the
    /// current threshold (unless the orbit is still far off).
    void apply_outlier_ramp(Run& run, int iteration,
                            std::vector<ObservationResidual>& residuals) {
        using namespace differential_correction;
        if (!run.settings.reject_outliers) return;
        if (run.settings.carpino_rejection) {
            flag_carpino_outliers(residuals, run.result.residuals,
                                  run.settings.carpino_keeps_gaia_fpr);
            return;
        }
        auto stats = ResidualCalculator<Frame>::compute_statistics(residuals,
                                                                   STATE_SIZE);
        if (iteration > 0 &&
            stats.rms_total.to_arcsec() < MAX_RMS_FOR_OUTLIER_RAMP_ARCSEC) {
            run.outlier_sigma = ramped_outlier_sigma(iteration, run.settings);
            ResidualCalculator<Frame>::identify_outliers(residuals,
                                                         run.outlier_sigma);
        }
    }

    /// Applies the correction, through the line search when enabled;
    /// false when no step improves the fit.
    bool has_moved(Run& run, const Eigen::VectorXd& corr) {
        if (run.settings.use_line_search) return perform_line_search(run, corr);
        run.state = differential_correction::apply_correction(
            run.state, corr.head(STATE_SIZE), 1.0);
        run.bias += corr.tail(run.bias.size());
        return true;
    }

    // Il line search deve valutare la stessa quantita' che le equazioni
    // normali minimizzano: il chi quadro, non l'RMS in arcsec.
    //
    // Su (1216) Askania, con osservazioni dal 1936, i due criteri
    // divergono: una lastra con residuo 30" e sigma 20" contribuisce
    // 900 alla somma dei quadrati e 2.25 al chi quadro. La correzione
    // ottima nel senso pesato faceva crescere l'RMS aritmetico e veniva
    // rifiutata a ogni alpha, cosi' che il fit non partiva affatto.
    bool perform_line_search(Run& run, const Eigen::VectorXd& correction) {
        using namespace differential_correction;
        const double current_metric = fit_metric(run.result.statistics);
        double alpha = 1.0;
        for (int attempt = 0; alpha >= run.settings.line_search_min_alpha &&
                              attempt < run.settings.max_line_search_steps;
             ++attempt) {
            auto trial =
                apply_correction(run.state, correction.head(STATE_SIZE), alpha);
            const Eigen::VectorXd trial_bias =
                run.bias + alpha * correction.tail(run.bias.size());
            if (trial_metric(run, trial, trial_bias) < current_metric) {
                run.state = trial;
                run.bias = trial_bias;
                return true;
            }
            alpha /= 2.0;
        }
        return false;
    }

    /// Fit metric of a trial state, with the current outlier flags.
    double trial_metric(const Run& run, const State& trial,
                        const Eigen::VectorXd& trial_bias) {
        auto trial_res =
            residual_calc_->compute_residuals(run.observations, trial);
        differential_correction::remove_sector_biases(
            trial_res, run.observations, trial_bias);
        for (size_t i = 0; i < run.result.residuals.size(); ++i)
            trial_res[i].outlier = run.result.residuals[i].outlier;
        return differential_correction::fit_metric(
            ResidualCalculator<Frame>::compute_statistics(trial_res,
                                                          STATE_SIZE));
    }

    BatchInputs batch_inputs(const Observations& obs,
                             const std::vector<size_t>& indices) {
        BatchInputs inputs;
        for (size_t idx : indices) {
            inputs.times.push_back(astdyn::time::to_tdb(obs[idx].time));
            auto p = residual_calc_->get_observer_position(obs[idx]);
            inputs.positions.push_back(p ? *p : ObserverPosition());
        }
        return inputs;
    }

    DesignMatrix build_design_matrix(
        const Observations& obs, const State& s,
        const std::vector<ObservationResidual>& res,
        const DifferentialCorrectorSettings& settings) {
        using namespace differential_correction;
        DesignMatrix dm;
        dm.valid_indices = valid_indices_of(res);
        if (dm.valid_indices.empty()) return dm;
        resize_design(dm, parameter_count(settings));
        const auto inputs = batch_inputs(obs, dm.valid_indices);
        auto batch =
            stm_computer_->compute_batch(s, inputs.times, inputs.positions);
        for (int i = 0; i < static_cast<int>(dm.valid_indices.size()); ++i) {
            const size_t k = dm.valid_indices[i];
            place_rows(dm, i, design_rows(batch[i], res[k], obs[k]));
            place_bias_columns(dm, i, obs[k]);
            dm.blocks.push_back(obs[k].correlation_block);
            dm.groups.push_back(obs[k].jackknife_group);
        }
        return dm;
    }

    // With sector biases the covariance of the elements is the 6x6 corner
    // of the full inverse: the biases' uncertainty is carried into it.
    static void store_covariance(Run& run, const Eigen::MatrixXd& inverse) {
        if (inverse.size() == 0) return;
        run.result.covariance =
            inverse.topLeftCorner<STATE_SIZE, STATE_SIZE>();
        const int biases = inverse.rows() - STATE_SIZE;
        run.result.bias_sigma =
            inverse.diagonal().tail(biases).cwiseSqrt();
    }

    /// Inverse of the normal matrix, elements first then the biases
    /// (empty without accepted observations).
    Eigen::MatrixXd compute_covariance_internal(
        const Observations& obs, const State& s,
        const std::vector<ObservationResidual>& res,
        const DifferentialCorrectorSettings& settings) {
        auto dm = build_design_matrix(obs, s, res, settings);
        if (dm.valid_indices.empty())
            return Eigen::MatrixXd::Zero(STATE_SIZE, STATE_SIZE);
        const auto normal_of = [&settings](const DesignMatrix& rows) {
            auto normal = differential_correction::normal_system(
                rows, settings.block_variances);
            differential_correction::add_bias_prior(
                normal, Eigen::VectorXd::Zero(normal.rhs.size() - STATE_SIZE));
            return normal;
        };
        if (settings.jackknife_covariance)
            return differential_correction::jackknife_covariance(
                dm, normal_of, settings.jackknife_min_groups);
        return normal_of(dm).matrix.inverse();
    }

    std::shared_ptr<ResidualCalculator<Frame>> residual_calc_;
    std::shared_ptr<StateTransitionMatrix<Frame>> stm_computer_;
};

}  // namespace astdyn::orbit_determination

#endif

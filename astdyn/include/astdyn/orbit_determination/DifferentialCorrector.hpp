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
#include "astdyn/orbit_determination/DifferentialCorrectorModel.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSteps.hpp"
#include "astdyn/orbit_determination/JackknifeCovariance.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorTrial.hpp"
#include "astdyn/orbit_determination/NongravColumns.hpp"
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
        : model_{rc, stm} {}

    /// Fit @p initial_state to the observations.
    DifferentialCorrectorResult<Frame> fit(
        const Observations& observations, const State& initial_state,
        const DifferentialCorrectorSettings& settings =
            DifferentialCorrectorSettings{}) {
        using namespace differential_correction;
        auto run =
            started_run(sorted_by_time(observations), initial_state, settings);
        for (int i = 0; i < settings.max_iterations; ++i) {
            run.result.iterations = i + 1;
            if (should_stop_after_iteration(run, i)) break;
        }
        run.result.final_state = run.state;
        run.result.bias = run.bias;
        run.result.nongrav_au_d2 = run.nongrav_au_d2;
        if (settings.compute_covariance)
            store_covariance(
                run, parameter_covariance(
                         model_, design_point(run, run.result.residuals)));
        return run.result;
    }

    /// The residual model the corrector fits with.
    std::shared_ptr<ResidualCalculator<Frame>> get_residual_calculator() const {
        return model_.residuals;
    }

private:
    using Run = differential_correction::FitRun<Frame>;

    /// One iteration: residuals, outliers, correction, step. True when
    /// the fit stops.
    bool should_stop_after_iteration(Run& run, int iteration) {
        using namespace differential_correction;
        auto residuals =
            model_.residuals->compute_residuals(run.observations, run.state);
        remove_sector_biases(residuals, run.observations, run.bias);
        apply_outlier_ramp(run, iteration, residuals);
        const auto dm =
            build_design_matrix(model_, design_point(run, residuals));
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

    /// Applies the correction, through the line search when enabled;
    /// false when no step improves the fit.
    bool has_moved(Run& run, const Eigen::VectorXd& corr) {
        if (run.settings.use_line_search) return perform_line_search(run, corr);
        using namespace differential_correction;
        move_to(run, trial_point(run, corr, 1.0));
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
            const auto trial = trial_point(run, correction, alpha);
            use_nongrav(run.settings, trial.nongrav_au_d2);
            if (trial_metric(run, trial.state, trial.bias) < current_metric) {
                move_to(run, trial);
                return true;
            }
            alpha /= 2.0;
        }
        use_nongrav(run.settings, run.nongrav_au_d2);
        return false;
    }

    /// Fit metric of a trial state, with the current outlier flags.
    double trial_metric(const Run& run, const State& trial,
                        const Eigen::VectorXd& trial_bias) {
        auto trial_res =
            model_.residuals->compute_residuals(run.observations, trial);
        differential_correction::remove_sector_biases(
            trial_res, run.observations, trial_bias);
        for (size_t i = 0; i < run.result.residuals.size(); ++i)
            trial_res[i].outlier = run.result.residuals[i].outlier;
        return differential_correction::fit_metric(
            ResidualCalculator<Frame>::compute_statistics(trial_res,
                                                          STATE_SIZE));
    }

    differential_correction::FitModel<Frame> model_;
};

}  // namespace astdyn::orbit_determination

#endif

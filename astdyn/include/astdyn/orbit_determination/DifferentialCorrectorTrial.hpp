/**
 * @file DifferentialCorrectorTrial.hpp
 * @brief The parameters of a fit run: where they start, and a trial step
 *        of the line search on all of them (elements, biases, A_k).
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_TRIAL_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_TRIAL_HPP

#include <Eigen/Dense>

#include "astdyn/orbit_determination/BlockNormalEquations.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSteps.hpp"
#include "astdyn/orbit_determination/NongravColumns.hpp"

namespace astdyn::orbit_determination::differential_correction {

/// Zero sector biases and the starting A_k, which the propagation takes.
template <typename Frame>
void start_parameters(FitRun<Frame>& run) {
    run.bias = Eigen::VectorXd::Zero(parameter_count(run.settings) -
                                     STATE_SIZE - nongrav_count(run.settings));
    run.nongrav_au_d2 = run.settings.nongrav_initial_au_d2;
    use_nongrav(run.settings, run.nongrav_au_d2);
}

/// A run at its starting point, before the first iteration.
template <typename Frame>
FitRun<Frame> started_run(const Observations& sorted_observations,
                          const physics::CartesianStateTyped<Frame>& state,
                          const DifferentialCorrectorSettings& settings) {
    FitRun<Frame> run{
        ExtraParameters{},
        sorted_observations,
        settings,
        state,
        std::max(settings.outlier_sigma, settings.outlier_max_sigma),
        INITIAL_PREVIOUS_RMS_ARCSEC,
        DifferentialCorrectorResult<Frame>{}};
    start_parameters(run);
    return run;
}

/// Every parameter of a run at one point.
template <typename Frame>
struct TrialPoint {
    physics::CartesianStateTyped<Frame> state;
    Eigen::VectorXd bias;
    Eigen::Vector3d nongrav_au_d2;
};

/// The parameters of @p run moved by @p alpha times @p correction.
template <typename Frame>
TrialPoint<Frame> trial_point(const FitRun<Frame>& run,
                              const Eigen::VectorXd& correction,
                              double alpha) {
    const auto& settings = run.settings;
    return {apply_correction(run.state, correction.head(STATE_SIZE), alpha),
            run.bias + alpha * correction.segment(STATE_SIZE, run.bias.size()),
            nongrav_moved(settings, run.nongrav_au_d2,
                          alpha * correction.tail(nongrav_count(settings)))};
}

/// @p run takes the parameters of @p point; the propagation its A_k.
template <typename Frame>
void move_to(FitRun<Frame>& run, const TrialPoint<Frame>& point) {
    run.state = point.state;
    run.bias = point.bias;
    run.nongrav_au_d2 = point.nongrav_au_d2;
    use_nongrav(run.settings, run.nongrav_au_d2);
}

/// Correlation block and jackknife group of the @p i-th accepted row pair.
inline void place_groups(DesignMatrix& dm,
                         const observations::OpticalObservation& obs) {
    dm.blocks.push_back(obs.correlation_block);
    dm.groups.push_back(obs.jackknife_group);
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_TRIAL_HPP

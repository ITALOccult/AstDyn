/**
 * @file DifferentialCorrectorSteps.hpp
 * @brief State of a running fit and the steps that do not need the models.
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_STEPS_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_STEPS_HPP

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorConstants.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination {

/// Residuals of a differential correction and how it went.
struct CorrectionHistory {
    std::vector<ObservationResidual> residuals;
    ResidualStatistics statistics;
    bool converged = false;
    int iterations = 0;
    std::vector<double> rms_history;
    std::vector<double> correction_norm;
    std::string rejection_reason;
};

/// Parameters fitted with the state, and the covariances.
struct CorrectionParameters {
    /// A1, A2, A3 of the fit [au/day^2] (settings.nongrav_parameters).
    Eigen::Vector3d nongrav_au_d2 = Eigen::Vector3d::Zero();
    /// With fitted A_k: covariance of the state (as @c covariance) and of
    /// the fitted A_k [au/day^2], in this order.
    Eigen::MatrixXd nongrav_covariance;
    astdyn::Matrix6d covariance = astdyn::Matrix6d::Zero();
    /// RA and Dec bias of each fitted sector, and their sigmas [rad].
    Eigen::VectorXd bias;
    Eigen::VectorXd bias_sigma;
};

/// Outcome of a differential correction.
template <typename Frame>
struct DifferentialCorrectorResult : CorrectionHistory, CorrectionParameters {
    physics::CartesianStateTyped<Frame> final_state;

    /// Status, iterations and final RMS on standard output.
    void print() const {
        std::cout << "\n========================================\n";
        std::cout << "OD Result Summary\n";
        std::cout << "========================================\n";
        std::cout << "Status: "
                  << (converged ? "✓ CONVERGED" : "✗ NOT CONVERGED") << "\n";
        std::cout << "Iterations: " << iterations << "\n";
        std::cout << "Final RMS: " << statistics.rms_total.to_arcsec()
                  << " arcsec\n";
        std::cout << "========================================\n\n";
    }
};

namespace differential_correction {

using Observations = std::vector<observations::OpticalObservation>;

/// Parameters fitted besides the state.
struct ExtraParameters {
    /// RA and Dec bias of each sector in settings.bias_groups [rad].
    Eigen::VectorXd bias = Eigen::VectorXd();
    /// A1, A2, A3 the propagation uses [au/day^2].
    Eigen::Vector3d nongrav_au_d2 = Eigen::Vector3d::Zero();
};

/// A fit in progress: observations, current state, outlier threshold.
template <typename Frame>
struct FitRun : ExtraParameters {
    const Observations observations;
    const DifferentialCorrectorSettings& settings;
    physics::CartesianStateTyped<Frame> state;
    double outlier_sigma;
    double previous_rms_arcsec;
    DifferentialCorrectorResult<Frame> result;
};

/// The observations in time order.
inline Observations sorted_by_time(const Observations& obs) {
    auto sorted = obs;
    std::sort(sorted.begin(), sorted.end(),
              [](const auto& a, const auto& b) { return a.time < b.time; });
    return sorted;
}

/// What the line search compares: the quantity the normal equations
/// minimise, the chi-square, where the weights give one.
inline double fit_metric(const ResidualStatistics& stats) {
    return stats.weighted_rms > 0.0 ? stats.weighted_rms
                                    : stats.rms_total.to_arcsec();
}

/// The outlier threshold drops by a fixed step at each iteration, from
/// outlier_max_sigma to outlier_min_sigma in outlier_ramp_steps steps.
inline double ramped_outlier_sigma(
    int iter, const DifferentialCorrectorSettings& settings) {
    // NON dipende da max_iterations: quello e' un limite di sicurezza, e un
    // fit ben condizionato che converge in due iterazioni deve scartare gli
    // outlier come uno che ne impiega venti.
    const int passi = std::max(1, settings.outlier_ramp_steps);
    const double t = std::min(1.0, (double)iter / (double)passi);
    return settings.outlier_max_sigma +
           t * (settings.outlier_min_sigma - settings.outlier_max_sigma);
}

/// True when the correction or the RMS change is negligible.
inline bool check_convergence(double corr_norm, double cur_rms, double prev_rms,
                              const DifferentialCorrectorSettings& settings) {
    if (corr_norm < MIN_CORRECTION_NORM) return true;
    return std::abs(prev_rms - cur_rms) < settings.rms_tolerance_arcsec;
}

/// The state moved by @p alpha times the correction [AU, AU/d].
template <typename Frame>
physics::CartesianStateTyped<Frame> apply_correction(
    const physics::CartesianStateTyped<Frame>& s, const Eigen::VectorXd& c,
    double a) {
    Eigen::VectorXd y = s.to_eigen_au_aud();
    y += a * c;
    return physics::CartesianStateTyped<Frame>::from_au_aud(s.epoch, y, s.gm);
}

/// The line search found no useful step at iteration @p iter.
template <typename Frame>
void stop_without_step(DifferentialCorrectorResult<Frame>& result, int iter) {
    if (iter == 0) {
        // Alla PRIMA iterazione nessun passo e' ancora stato compiuto: se
        // gia' la correzione iniziale non migliora nulla, il fit non e'
        // partito. Non e' un minimo raggiunto, e l'orbita di partenza va
        // conservata.
        result.rejection_reason =
            "il line search non trova alcun passo utile alla "
            "prima iterazione: il fit non e' partito";
        result.converged = false;
    } else {
        // Dopo almeno un passo, "nessun miglioramento possibile" e' la
        // definizione di minimo raggiunto.
        result.rejection_reason =
            "minimo raggiunto: nessuna correzione migliora la "
            "soluzione";
        result.converged = true;
    }
}

/// Statistics and residuals of the current iteration.
///
/// Le statistiche si calcolano QUI, prima del line search: i residui sono
/// gia' disponibili, e un'uscita anticipata lasciava altrimenti la
/// struttura vuota. Il chiamante leggeva zero osservazioni e RMS zero da un
/// fit che si dichiarava riuscito, e sostituiva comunque l'orbita.
template <typename Frame>
void record_statistics(DifferentialCorrectorResult<Frame>& result,
                       const std::vector<ObservationResidual>& residuals) {
    result.statistics =
        ResidualCalculator<Frame>::compute_statistics(residuals, STATE_SIZE);
    result.residuals = residuals;
}

/// Records the step and tells whether the fit has converged.
template <typename Frame>
bool is_converged_after_step(FitRun<Frame>& run, const Eigen::VectorXd& corr) {
    auto& result = run.result;
    const double rms_arcsec = result.statistics.rms_total.to_arcsec();
    result.rms_history.push_back(rms_arcsec);
    result.correction_norm.push_back(corr.norm());
    if (check_convergence(corr.norm(), rms_arcsec, run.previous_rms_arcsec,
                          run.settings)) {
        result.converged = true;
        return true;
    }
    run.previous_rms_arcsec = rms_arcsec;
    return false;
}

}  // namespace differential_correction
}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_STEPS_HPP

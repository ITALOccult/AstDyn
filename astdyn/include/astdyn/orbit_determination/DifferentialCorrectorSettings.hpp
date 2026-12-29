/**
 * @file DifferentialCorrectorSettings.hpp
 * @brief Settings of the differential corrector (defaults only).
 */

#ifndef ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_SETTINGS_HPP
#define ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_SETTINGS_HPP

#include "astdyn/core/IOCConfig.hpp"
#include "astdyn/core/physics_types.hpp"

#include <Eigen/Dense>
#include <functional>
#include <vector>

namespace astdyn::orbit_determination {

/// Variance shared by the errors of one block of observations [rad^2].
struct BlockVariance {
    double ra_rad2 = 0.0;
    double dec_rad2 = 0.0;
};

/// Limits of the iterations and of the outlier rejection.
struct CorrectionLimits {
    int max_iterations = 20;
    physics::Distance convergence_tolerance = physics::Distance::from_au(1e-6);
    double outlier_sigma = 3.0;
    double outlier_max_sigma = 10.0;
    double outlier_min_sigma = 3.0;
    bool reject_outliers = true;
};

/// Outputs of the corrections and line search.
struct LineSearchSettings {
    bool compute_covariance = true;
    bool verbose = false;
    bool use_line_search = true;
    double line_search_min_alpha = 1e-4;
    int outlier_ramp_steps =
        3;  ///< Iterazioni per passare da
            ///< outlier_max_sigma a outlier_min_sigma.
            ///< Slegato da max_iterations, che e' un
            ///< limite di sicurezza e non deve
            ///< influenzare quali osservazioni si scartano.
    int max_line_search_steps =
        5;  ///< Tetto ai dimezzamenti di alpha: ogni
            ///< tentativo costa una propagazione completa,
            ///< e da 1 a 1e-4 sarebbero 14 tentativi.
    double rms_tolerance_arcsec = 0.001;
};

/// Guard against steps that unbind the orbit.
struct EnergyBarrierSettings {
    bool check_energy_barrier = true;
    double energy_barrier_fraction = 0.5;
};

/// Block variances, group biases and fitted accelerations.
struct SharedErrorSettings {
    /// Shared variance of each correlation_block of the observations:
    /// covariance sigma^2 I + b^2 1 1^T inside a block (group weighting).
    std::vector<BlockVariance> block_variances;
    /// TESS sectors with an (RA, Dec) bias fitted with the orbit.
    int bias_groups = 0;
    /// Non-gravitational A_k fitted with the orbit (1, 2, 3: A1, A2, A3 of
    /// PropagatorSettings), after the sector biases; empty: none.
    std::vector<int> nongrav_parameters;
    /// A1, A2, A3 [au/day^2] the fit starts from.
    Eigen::Vector3d nongrav_initial_au_d2 = Eigen::Vector3d::Zero();
    /// Makes the propagation of the fit use the given A1, A2, A3.
    std::function<void(const Eigen::Vector3d&)> apply_nongrav;
};

/// Iteration limits, outlier rejection and line search of a fit.
struct DifferentialCorrectorSettings : CorrectionLimits,
                                       LineSearchSettings,
                                       EnergyBarrierSettings,
                                       SharedErrorSettings {
    /// Rejection on the chi-square of each observation, with recovery
    /// (Carpino et al. 2003), in place of the ramp.
    bool carpino_rejection = false;
    /// The Carpino rejection never flags the Gaia FPR observations (258):
    /// with sigmas of a few mas their chi-square crosses the threshold on
    /// orbits that are otherwise fine.
    bool carpino_keeps_gaia_fpr = false;
    /// Covariance from the spread of the solutions without each
    /// jackknife_group of the observations, never below the inverse of the
    /// normal matrix, in place of that inverse.
    bool jackknife_covariance = false;
    /// CR2 covariance over the same groups, never below the formal one; it
    /// comes before the jackknife.
    bool cluster_covariance = false;
    /// With fewer jackknife groups the covariance stays the formal one.
    int jackknife_min_groups = 10;

    /// The defaults overridden by the diffcorr.* keys of @p cfg.
    static DifferentialCorrectorSettings from_config(
        const core::IOCConfig& cfg);
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_DIFFERENTIAL_CORRECTOR_SETTINGS_HPP

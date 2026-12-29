#pragma once
/**
 * @file FitOptions.hpp
 * @brief Every choice of the orbit fit, as one struct of the pipeline API.
 *
 * The same choices as the configuration keys fit.profile and diffcorr.*
 * (see docs/API_PIPELINE.md for the table). The defaults are the ITALOCCULT
 * profile; FitOptions::of(FitProfile::LEGACY) gives the fit of release 4.2.1.
 *
 * @code
 * using namespace astdyn::pipeline;
 * Session session(options);                      // config file, if any
 * FitOptions fit = fit_options_of(session.config());
 * fit.covariance.is_jackknife = false;           // one choice changed
 * session.set_fit_options(fit);
 * @endcode
 */

#include "astdyn/AstDynEngineTypes.hpp"

#include <string>

namespace astdyn::pipeline {

/// Gaia FPR astrometry added to the observations of the fit.
struct GaiaFprOptions {
    GaiaFprSource source = GaiaFprSource::ARCHIVE;
    std::string cache_dir = DEFAULT_GAIA_FPR_CACHE;
    bool has_light_deflection = true;  ///< Sun's bending of the Gaia places
    bool has_photocentre = true;  ///< Gaia places at the centre of light
};

/// Weights of the observations.
struct WeightOptions {
    observations::NightWeightingModel night_weighting =
        observations::NightWeightingModel::JPL;
    bool has_station_floor = true;
    orbit_determination::GroupWeightingMode group_weighting =
        orbit_determination::GroupWeightingMode::OFF;
    double station_weight_min = orbit_determination::STATION_FACTOR_MIN;
};

/// Star catalogue debiasing.
struct DebiasingOptions {
    CatalogDebiasing catalog = CatalogDebiasing::EGGL2020;
    std::string eggl2020_table = DEFAULT_EGGL2020_TABLE;
};

/// Covariance of the fitted orbit.
struct CovarianceOptions {
    /// Jackknife over groups of observations, never below the formal one.
    bool is_jackknife = true;
    int jackknife_min_groups =
        orbit_determination::group_weighting::MIN_JACKKNIFE_GROUPS;
    /// CR2 over the same groups, never below the formal covariance; it comes
    /// before the jackknife.
    bool is_cluster = false;
};

/// Rejection of the outliers.
struct RejectionOptions {
    bool is_carpino = true;
    bool keeps_gaia_fpr = true;
};

/// Every choice of the orbit fit; the defaults are FitProfile::ITALOCCULT.
struct FitOptions {
    FitProfile profile = FitProfile::ITALOCCULT;
    GaiaFprOptions gaia_fpr;
    WeightOptions weights;
    DebiasingOptions debiasing;
    CovarianceOptions covariance;
    RejectionOptions rejection;
    bool is_rkf78 = true;  ///< RKF78 in the fit (diffcorr.fit_rkf78)

    /// The choices of @p profile.
    [[nodiscard]] static FitOptions of(FitProfile profile);
};

/// The fit choices @p config holds.
[[nodiscard]] FitOptions fit_options_of(const AstDynConfig& config);

/// @p config with RKF78 in place of the fixed-step RK4 when
/// diffcorr.fit_rkf78 asks: the integrator of the orbit fit.
[[nodiscard]] AstDynConfig with_fit_integrator(AstDynConfig config);

/// Writes every choice of @p options into @p config.
void apply_fit_options(const FitOptions& options, AstDynConfig& config);

}  // namespace astdyn::pipeline

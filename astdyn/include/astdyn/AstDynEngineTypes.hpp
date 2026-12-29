/**
 * @file AstDynEngineTypes.hpp
 * @brief Configuration and results of AstDynEngine (no function bodies).
 */
#ifndef ASTDYN_ASTDYN_ENGINE_TYPES_HPP
#define ASTDYN_ASTDYN_ENGINE_TYPES_HPP

#include "astdyn/observations/NightWeighting.hpp"
#include "astdyn/observations/Occult4Astrometry.hpp"
#include "astdyn/observations/StationWeightTable.hpp"
#include "astdyn/orbit_determination/StationWeights.hpp"
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/close_approach/CloseApproach.hpp"
#include "astdyn/core/Enums.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/orbit_determination/GroupWeighting.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"
#include "astdyn/orbit_determination/STMSettings.hpp"
#include "astdyn/propagation/PropagatorSettings.hpp"

#include <Eigen/Core>
#include <string>
#include <vector>

namespace astdyn {

/// Returns the default path for the planetary ephemeris file.
/// Priority: ASTDYN_EPHEMERIS_PATH env var →
/// ~/.ioccultcalc/ephemerides/de441.bsp if present →
/// ~/.ioccultcalc/ephemerides/de440s.bsp (what ioccultcalc_setup.py installs) →
/// "de441.bsp"
std::string resolve_default_ephemeris_path();

/// Preset of every choice of the orbit fit (key fit.profile, option
/// --fit-profile); the single diffcorr.* keys, when given, override it.
enum class FitProfile {
    /// The treatment measured against the observed conjunctions of 20
    /// Occult4 events of 2026: Gaia FPR astrometry, JPL night weights with
    /// the station floor, Eggl 2020 debiasing, jackknife covariance, Carpino
    /// rejection that leaves the Gaia observations alone.
    ITALOCCULT,
    /// The fit of release 4.2.1, results unchanged.
    LEGACY
};

/// Where the Gaia FPR astrometry of the fit comes from (diffcorr.gaia_fpr).
enum class GaiaFprSource {
    OFF,        ///< none
    COMPANION,  ///< only <stem>_gaia_fpr.csv beside the .rwo (4.2)
    ARCHIVE     ///< that file, else the cache, else the Gaia archive
};

/// Star catalogue debiasing of the observations (diffcorr.catalog_debiasing).
enum class CatalogDebiasing {
    FCCT14,    ///< AstDyS's, already in the .rwo (Farnocchia et al. 2015)
    EGGL2020,  ///< JPL's (Eggl et al. 2020), table bias.dat
    NONE       ///< the FCCT14 bias of the .rwo added back
};

/// bias.dat of Eggl et al. (2020) unless diffcorr.catalog_debiasing names
/// another file (ssd.jpl.nasa.gov/ftp/ssd/debias/debias_2018.tgz).
inline constexpr const char* DEFAULT_EGGL2020_TABLE =
    "~/.ioccultcalc/debias/bias.dat";

/// Where the downloaded Gaia FPR astrometry is kept (diffcorr.gaia_fpr_cache).
inline constexpr const char* DEFAULT_GAIA_FPR_CACHE = "~/.ioccultcalc/gaia_fpr";

/// Forces and integrator of an engine (part of AstDynConfig).
struct ForceAndIntegratorConfig {
    // Propagation settings
    propagation::PropagatorSettings propagator_settings;

    // Integrator settings
    IntegratorType integrator_type =
        IntegratorType::RK4;         ///< RK4, RKF78, AAS, etc.
    double initial_step_size = 0.1;  ///< Initial step size [days]
    /// Integration tolerance. 1e-14 since 2026-12-05: RKF78 on (9091) against
    /// Horizons after 3000 days, 41 km at 1e-12, 5.8 km at 1e-13, 0.067 km at
    /// 1e-14 (0.2 s).
    double tolerance = 1e-14;
    /// AAS time-symmetric step: no secular energy drift (symplectic-like), ~4x
    /// the cost.
    bool aas_time_symmetric = false;
    double aas_precision = 1e-2;  ///< AAS step precision (order 6 since
                                  ///< 2026-12-05; was 1e-4 with order 4)
};

/// Planetary and asteroid ephemerides of an engine.
struct EphemerisConfig {
    // Ephemeris Configuration
    EphemerisType ephemeris_type =
        EphemerisType::DE441;  ///< Analytical, DE441 (Default to high
                               ///< precision)
    std::string ephemeris_file = resolve_default_ephemeris_path();
    std::string asteroid_ephemeris_file = "";
};

/// Iterations and outlier rejection of the differential corrections.
struct CorrectionConfig {
    // Differential correction settings
    int max_iterations = 10;              ///< Maximum DC iterations
    double convergence_threshold = 1e-6;  ///< Convergence threshold
    double outlier_sigma =
        3.0;  ///< Outlier rejection threshold (legacy/default)
    double outlier_max_sigma = 10.0;  ///< Carpentry start sigma
    double outlier_min_sigma = 3.0;   ///< Carpentry end sigma
};

/// Whether an orbit is fitted, on which arc and tolerance.
struct FitArcConfig {
    // Fit orbitale on-demand (Fase 5)
    bool fit_enabled = false;  ///< Attiva il fit come parametro di calcolo
    double fit_obs_years =
        0.0;  ///< Usa solo le osservazioni degli ultimi N anni (0 = tutte)
    double fit_tolerance = 0.0;  ///< Tolleranza dell'integratore durante il fit
                                 ///< (0 = usa quella corrente)
    bool fit_batch_deweighting = true;  ///< sigma * sqrt(N/4) per N > 4
                                        ///< osservazioni per notte (Veres 2017)
};

/// Preset of the fit and its Gaia FPR observations.
struct FitGaiaFprConfig {
    /// Preset the fit_* choices below came from (fit.profile).
    FitProfile fit_profile = FitProfile::ITALOCCULT;
    /// Gaia FPR astrometry added to the .rwo and MPC observations
    /// (diffcorr.gaia_fpr: off, companion, archive).
    GaiaFprSource fit_gaia_fpr = GaiaFprSource::ARCHIVE;
    /// Cache of the downloaded Gaia FPR files (diffcorr.gaia_fpr_cache).
    std::string fit_gaia_fpr_cache_dir = DEFAULT_GAIA_FPR_CACHE;
    /// A fit that wants the archive's Gaia FPR and cannot have it (off line
    /// and not cached) stops instead of going on without
    /// (diffcorr.gaia_fpr_required).
    bool fit_gaia_fpr_required = false;
};

/// Errors shared by nights, stations and groups; covariance.
struct FitGroupConfig {
    /// Errors shared by the observations of one night (diffcorr.
    /// night_weighting: veres, jpl, astdys, correlated). Only with
    /// fit_batch_deweighting on.
    observations::NightWeightingModel fit_night_weighting =
        observations::NightWeightingModel::JPL;
    /// Sigmas raised to the residual scatter of their station once the
    /// night model removed AstDyS's night factor (diffcorr.station_floor).
    bool fit_station_floor = true;
    /// Second pass with weights measured on groups of observations
    /// (diffcorr.group_weighting: off, k, k_block, k_block_bias).
    orbit_determination::GroupWeightingMode fit_group_weighting =
        orbit_determination::GroupWeightingMode::OFF;
    /// Covariance of the fit from the jackknife over groups of observations,
    /// never below the formal one, instead of the formal one
    /// (diffcorr.covariance: formal, jackknife).
    bool fit_jackknife_covariance = true;
    /// CR2 covariance over the same groups, never below the formal one, in
    /// place of the jackknife (diffcorr.covariance: cr2).
    bool fit_cluster_covariance = false;
    /// Fewer groups than this and the covariance stays the formal one
    /// (diffcorr.jackknife_min_groups).
    int fit_jackknife_min_groups =
        orbit_determination::group_weighting::MIN_JACKKNIFE_GROUPS;
};

/// Rejection of the outliers of a fit.
struct FitRejectionConfig {
    /// Rejection of Carpino et al. (2003), as JPL and AstDyS, in place of
    /// the ramp (diffcorr.outlier_rejection: ramp, carpino); the group
    /// weighting always uses it.
    bool fit_carpino_rejection = true;
    /// The Carpino rejection leaves the Gaia FPR observations in
    /// (diffcorr.carpino_keeps_gaia): their mas sigmas put ~430 of them over
    /// the threshold on (316) Goberta, and the track 53 km off.
    bool fit_carpino_keeps_gaia_fpr = true;
};

/// Occultations and accelerations that join a fit.
struct FitAdditionsConfig {
    /// Asteroid~Observations.xml of Occult4 whose occultations join the fit
    /// as astrometry (diffcorr.occultations); empty: none.
    std::string fit_occultations_file;
    /// Only occultations before this MJD (UTC) join it
    /// (diffcorr.occultations_before_mjd); 0: all.
    double fit_occultations_before_mjd = 0.0;
    /// Uncertainty of those occultations (diffcorr.occultations_sigmas:
    /// radec, path).
    observations::OccultationSigmas fit_occultations_sigmas =
        observations::OccultationSigmas::RADEC;
    /// The records of the same events in the .rwo and .mpc leave the fit
    /// (diffcorr.occultations_replace_catalog).
    bool fit_occultations_replace_catalog = false;
    /// Non-gravitational A_k fitted with the orbit (diffcorr.nongrav_fit:
    /// none, a2, a1a2, a1a2a3): 1, 2, 3 for A1, A2, A3; empty: none.
    std::vector<int> fit_nongrav_parameters;
};

/// Biases removed from the observations of a fit.
struct FitDebiasingConfig {
    /// Table of the TESS sector biases removed from the C57 observations
    /// before the fit (diffcorr.tess_sector_bias); empty: none.
    std::string fit_tess_sector_bias_file;
    /// Catalogue debiasing (diffcorr.catalog_debiasing: fcct14, eggl2020,
    /// none, or the path of a bias.dat, which means eggl2020 with it).
    CatalogDebiasing fit_catalog_debiasing = CatalogDebiasing::EGGL2020;
    /// bias.dat of the eggl2020 debiasing; when it is missing the fit keeps
    /// FCCT14 and says so.
    std::string fit_catalog_debiasing_file = DEFAULT_EGGL2020_TABLE;
};

/// Station weights and integrator of a fit.
struct FitStationConfig {
    /// Sigmas of Veres et al. (2017), as JPL, in place of the .rwo ones
    /// and of the station floors (diffcorr.station_sigmas: astdys,
    /// veres2017).
    bool fit_veres2017_sigmas = false;
    bool fit_station_weights =
        true;  ///< secondo passaggio con pesi per stazione dai residui
    /// Smallest factor of those weights (diffcorr.station_weight_min): 1,
    /// they only widen the sigmas; 0.5 in release 4.2.1 (profile legacy).
    double fit_station_weight_min =
        orbit_determination::STATION_FACTOR_MIN;
    /// The fit integrates with RKF78 at the configured tolerance, as the
    /// predictions do, in place of the default fixed-step RK4
    /// (diffcorr.fit_rkf78). RK4 at 0.1 day put (3200) Phaethon, 0.14 AU from
    /// the Sun at perihelion, 4" off; on the main belt the two differ by at
    /// most 1.8 mas. Off in the profile legacy (release 4.3.1).
    bool fit_rkf78 = true;
};

/// How a fit computes the Gaia places and widens their sigmas.
struct FitGaiaPlaceConfig {
    /// The computed Gaia positions are bent by the Sun, for the asteroid at
    /// its finite distance (diffcorr.gaia_light_deflection): Gaia publishes
    /// them without that correction. Off in the profile legacy.
    bool fit_gaia_light_deflection = true;
    /// The computed Gaia positions are those of the photocentre of a
    /// Lommel-Seeliger sphere of diameter fit_target_diameter_km, not of the
    /// centre (diffcorr.gaia_photocentre). Without a measured diameter: no
    /// shift, and GaiaTargetDiameter::is_missing. Off in the profile legacy.
    bool fit_gaia_photocentre = true;
    /// Gaia FPR sigmas gain, in quadrature, this fraction of the apparent
    /// diameter of the asteroid (diffcorr.gaia_fpr_size_factor; 0: none):
    /// Gaia measures the photocentre, whose offset from the centre of figure
    /// (shape, albedo, phase) grows with the apparent size and is not in the
    /// FPR uncertainties.
    double fit_gaia_fpr_size_factor = 0.0;
    /// Diameter of the asteroid being fitted [km], for the two terms above; set
    /// per asteroid from --asteroid-info. 0: the measured one of allnum.db, if
    /// any (gaia_target_diameter()).
    double fit_target_diameter_km = 0.0;
};

/// Where the sigmas of a fit come from, and its STM.
struct FitSigmaSourceConfig {
    /// Come AstDyS: usa solo le osservazioni selezionate nel .rwo (colonna A) e
    /// nessun rigetto proprio degli outlier. Va insieme a fit_batch_deweighting
    /// e fit_station_weights spenti per avere i pesi a priori del .rwo.
    bool fit_use_rwo_selection = false;
    /// Sigmas of the newer MPC observations from the ADES uncertainties in
    /// the .rms file next to the .mpc (at least 0.2"), instead of 0.5". Off:
    /// on 24 OWC events the track moved from 25 to 33 km from JPL's (median).
    bool fit_use_reported_uncertainties = false;
    /// Station weight table (observations::StationWeightTable) that gives
    /// the sigmas of the newer MPC observations; empty: 0.5".
    std::string fit_station_weight_table;
    /// The table's RMS times this are the sigmas used.
    double fit_station_weight_table_factor =
        observations::STATION_TABLE_DEFAULT_SIGMA_FACTOR;
    /// Partial derivatives of the fit: integrator and Jacobian of the STM
    /// (keys stm.integrator, stm.jacobian). Defaults: dedicated RKF78 and
    /// gravity Jacobian, as in every release up to 3.x.
    orbit_determination::STMSettings stm;
};

/// Close approaches and occultations.
struct SearchConfig {
    // Close approach settings
    close_approach::CloseApproachSettings ca_settings;

    // Occultation Settings
    astrometry::OccultationConfig occultation_settings;
};

/// Effects applied to the computed places.
struct ResidualConfig {
    // Residual calculation settings
    bool aberrazione_differenziale = true;  ///< Apply annual aberration
    bool light_time_correction = true;      ///< Apply light-time correction
    bool deflessione_relativistica = true;  ///< Apply light deflection (GR)
};

/**
 * @brief Configuration for OrbFit engine
 *
 * The fit_* defaults are those of FitProfile::ITALOCCULT;
 * apply_fit_profile() (FitProfile.hpp) sets either preset.
 */
struct AstDynConfig : ForceAndIntegratorConfig,
                      EphemerisConfig,
                      CorrectionConfig,
                      FitArcConfig,
                      FitGaiaFprConfig,
                      FitGroupConfig,
                      FitRejectionConfig,
                      FitAdditionsConfig,
                      FitDebiasingConfig,
                      FitStationConfig,
                      FitGaiaPlaceConfig,
                      FitSigmaSourceConfig,
                      SearchConfig,
                      ResidualConfig {
    // Output settings
    bool verbose = true;            ///< Verbose output
    bool save_residuals = true;     ///< Save residual plots
    bool compute_ephemeris = true;  ///< Compute ephemeris

    // Time settings
    /// IERS file loaded from the key earth_orientation.file; empty: default.
    std::string eop_file = "";

    // Catalog Settings
    std::string preferred_catalog =
        "gaia_dr3";                      ///< gaia_dr3, ucac4 (placeholder)
    std::string catalog_bias_file = "";  ///< Path to catalog bias CSV file
};

/// The diameter of the asteroid being fitted, as its Gaia places need it.
struct GaiaTargetDiameter {
    /// The size enters the fit: photocentre or size sigma, with Gaia data.
    bool is_wanted = false;
    bool is_missing = false;   ///< wanted, and no diameter is measured
    double diameter_km = 0.0;  ///< 0: not wanted, or missing
};

/// Orbit of a fit, its covariance and the residuals it leaves.
struct FittedOrbitAndResiduals {
    physics::KeplerianStateTyped<core::ECLIPJ2000>
        orbit;  ///< Fitted orbital elements
    /// Covariance (6x6) of the Cartesian state at the epoch of the fit,
    /// ECLIPJ2000, AU and AU/day: (A^T W A)^-1 with the a priori weights, not
    /// scaled by chi^2.
    Eigen::MatrixXd covariance;
    std::vector<double> residuals_ra;   ///< RA residuals [arcsec]
    std::vector<double> residuals_dec;  ///< Dec residuals [arcsec]
    // Tutti inizializzati: un fit che esce prima di popolarli lasciava valori
    // indeterminati, e `converged` non inizializzato risultava vero abbastanza
    // spesso da far sostituire l'orbita con il risultato di un fit mai
    // avvenuto.
    double rms_ra = 0.0;               ///< RMS of RA residuals [arcsec]
    double rms_dec = 0.0;              ///< RMS of Dec residuals [arcsec]
    double rms_total_arcsec = 0.0;     ///< Total RMS [arcsec]
};

/// Statistics of a fit.
struct FitQuality {
    double chi_squared = 0.0;          ///< Chi-squared statistic
    int degrees_of_freedom = 0;        ///< 2 * accepted observations - 6
    double reduced_chi_squared = 0.0;  ///< chi^2 / degrees of freedom
    int num_observations = 0;          ///< Number of observations used
    int num_rejected = 0;              ///< Number of rejected outliers
    int num_iterations = 0;            ///< Number of DC iterations
};

/**
 * @brief Results from orbit determination
 */
struct OrbitDeterminationResult : FittedOrbitAndResiduals, FitQuality {
    bool converged = false;            ///< Convergence flag
    std::string exit_reason;  ///< Motivo dell'uscita dal ciclo di correzione
    /// A1, A2, A3 [au/day^2] the orbit was fitted with (fitted or given).
    Eigen::Vector3d nongrav_au_d2 = Eigen::Vector3d::Zero();
    /// With fitted A_k (fit_nongrav_parameters): covariance of the state,
    /// as @c covariance, and of the fitted A_k [au/day^2].
    Eigen::MatrixXd nongrav_covariance;
    /// The size the Gaia places were computed for (GaiaTargetDiameter.hpp).
    GaiaTargetDiameter gaia_target;
};

/**
 * @brief Apparent position results for occultations
 */
struct ApparentPlace {
    time::EpochTDB epoch;
    astrometry::RightAscension ra;
    astrometry::Declination dec;
    physics::Distance dist;
};

}  // namespace astdyn

#endif  // ASTDYN_ASTDYN_ENGINE_TYPES_HPP

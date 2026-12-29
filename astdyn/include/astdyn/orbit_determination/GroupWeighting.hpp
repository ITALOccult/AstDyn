/**
 * @file GroupWeighting.hpp
 * @brief Second pass of the fit with weights measured on groups of
 *        observations (station and year, or TESS sector).
 *
 * One pass, as in Vavilov et al. (2026): the residuals of the first fit give
 * each group a factor K on its sigmas (only up: with the night models 62% of
 * the events fell within 1 sigma, the sigmas were too tight), optionally an
 * error shared inside a night or sector (Desmars et al. 2015: N b^2 +
 * sigma^2 for the mean of N), and a bias for the TESS sectors whose mean
 * residual is significant.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_HPP
#define ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_HPP

#include <string>
#include <vector>

#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"

namespace astdyn::orbit_determination {

/// What the second pass adds to the first fit.
enum class GroupWeightingMode {
    OFF,          ///< no second pass: the results stay as they were
    K,            ///< factor K per group on the sigmas of the first fit
    K_BLOCK,      ///< K on the station sigmas, plus the error shared inside
                  ///< each night (TESS: each sector)
    K_BLOCK_BIAS  ///< as K_BLOCK, with a fitted bias for the TESS sectors
                  ///< whose mean residual is significant
};

/// The mode named @p name (off, k, k_block, k_block_bias).
/// @throws std::invalid_argument for any other name.
GroupWeightingMode group_weighting_mode_named(const std::string& name);

/// Sets the jackknife_group of every observation: its station and year
/// when that has MIN_GROUP_OBSERVATIONS, else its station; TESS always by
/// sector.
/// @return the number of groups.
int assign_jackknife_groups(std::vector<observations::OpticalObservation>& obs);

/// True for "jackknife", false for "formal" (diffcorr.covariance).
/// @throws std::invalid_argument for any other name.
bool is_jackknife_covariance_named(const std::string& name);

/// True for "cr2", the covariance over groups with the formal one as floor
/// (diffcorr.covariance); every other name is left to
/// is_jackknife_covariance_named.
bool is_cluster_covariance_named(const std::string& name);

/// true for "carpino", false for "ramp".
/// @throws std::invalid_argument for any other name.
bool is_carpino_rejection_named(const std::string& name);

/// Measured weights of one group, for the log.
struct GroupReport {
    std::string group;
    int observations = 0;
    double sigma_factor = 1.0;
    double shared_ra_arcsec = 0.0;
    double shared_dec_arcsec = 0.0;
    bool is_biased = false;
};

/// What the second pass changes, observation by observation.
struct GroupPlan {
    std::vector<double> sigma_factors;
    std::vector<int> blocks;
    std::vector<int> bias_groups;
    std::vector<BlockVariance> block_variances;
    int bias_group_count = 0;
    /// The biased sectors, by bias_group.
    std::vector<std::string> biased_sectors;
    std::vector<GroupReport> groups;
};

/// The first fit, as the group weighting reads it.
struct FirstFit {
    /// Observations with the sigmas the factors apply to.
    const std::vector<observations::OpticalObservation>& observations;
    /// Residuals of the first fit (any order: matched by station and time).
    const std::vector<ObservationResidual>& residuals;
};

/**
 * @brief Factors, blocks and biased sectors measured on the first fit.
 *
 * Groups: station and year, a TESS sector for C57; one with fewer than
 * MIN_GROUP_OBSERVATIONS accepted residuals joins its station's other
 * years, and keeps its sigmas when still short. K^2 is the mean of the
 * squared normalised residuals of the group, less the shared part, over
 * (1 - m / n) with the m = 6 elements spread over all n equations.
 */
GroupPlan plan_group_weighting(GroupWeightingMode mode, const FirstFit& fit);

/// Applies @p plan to the observations (same order as the plan's FirstFit)
/// and to the settings of the second pass, with Carpino's rejection.
void apply_group_plan(const GroupPlan& plan,
                      std::vector<observations::OpticalObservation>& obs,
                      DifferentialCorrectorSettings& settings);

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_ORBIT_DETERMINATION_GROUP_WEIGHTING_HPP

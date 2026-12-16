/**
 * @file GroupRefit.hpp
 * @brief The pass of the fit with weights measured per group (§8.3quater).
 */
#ifndef ASTDYN_ENGINE_GROUP_REFIT_HPP
#define ASTDYN_ENGINE_GROUP_REFIT_HPP

#include <iomanip>
#include <iostream>
#include <vector>

#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"
#include "astdyn/orbit_determination/GroupWeighting.hpp"
#include "astdyn/orbit_determination/GroupWeightingConstants.hpp"

namespace astdyn::group_refit {

/// What the group weighting starts from: observations, settings, mode.
struct GroupPass {
    std::vector<observations::OpticalObservation> observations;
    orbit_determination::DifferentialCorrectorSettings dc;
    orbit_determination::GroupWeightingMode mode;
};

inline void print_group_plan(const orbit_determination::GroupPlan& plan) {
    for (const auto& g : plan.groups)
        std::cout << "[gruppi] " << g.group << ": " << g.observations
                  << " oss., K " << std::setprecision(
                         orbit_determination::group_weighting::LOG_DIGITS)
                  << g.sigma_factor << ", b RA " << g.shared_ra_arcsec
                  << "\" Dec " << g.shared_dec_arcsec << "\""
                  << (g.is_biased ? ", bias" : "") << "\n";
}

/// Component @p k of @p values in arcsec (0 when missing).
inline double arcsec_at(const Eigen::VectorXd& values, int k) {
    return k < values.size() ? values(k) * constants::RAD_TO_ARCSEC : 0.0;
}

template <typename Result>
void print_sector_biases(const orbit_determination::GroupPlan& plan,
                         const Result& fit) {
    constexpr int per_group =
        orbit_determination::group_weighting::BIAS_PARAMETERS_PER_GROUP;
    for (int g = 0; g < static_cast<int>(plan.biased_sectors.size()); ++g) {
        const int ra = per_group * g;
        std::cout << "[gruppi] bias " << plan.biased_sectors[g] << ": RA "
                  << arcsec_at(fit.bias, ra) << " +- "
                  << arcsec_at(fit.bias_sigma, ra) << "\", Dec "
                  << arcsec_at(fit.bias, ra + 1) << " +- "
                  << arcsec_at(fit.bias_sigma, ra + 1) << "\"\n";
    }
}

/// One more pass with the weights measured on the groups of the first fit
/// (Vavilov et al. 2026: one pass, no iteration). The first fit stays when
/// the mode is off, when it did not converge, or when the second does not.
template <typename Fitter, typename Result>
Result with_group_pass(Fitter& fitter, Result first, GroupPass pass) {
    if (pass.mode == orbit_determination::GroupWeightingMode::OFF ||
        !first.converged)
        return first;
    const auto plan = orbit_determination::plan_group_weighting(
        pass.mode, {pass.observations, first.residuals});
    orbit_determination::apply_group_plan(plan, pass.observations, pass.dc);
    print_group_plan(plan);
    auto second = fitter.fit(pass.observations, first.final_state, pass.dc);
    print_sector_biases(plan, second);
    if (second.converged) return second;
    std::cout << "[gruppi] secondo passaggio non convergente: resta il primo\n";
    return first;
}

}  // namespace astdyn::group_refit

#endif  // ASTDYN_ENGINE_GROUP_REFIT_HPP

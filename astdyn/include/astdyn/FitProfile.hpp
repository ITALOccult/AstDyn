/**
 * @file FitProfile.hpp
 * @brief The two presets of the orbit fit and the names of its choices.
 *
 * fit.profile selects every choice of the fit at once; the single
 * diffcorr.* keys then override what they name. ITALOCCULT is what the
 * December 2026 bench against observed Occult4 conjunctions supports,
 * LEGACY keeps the results of release 4.2.1 bit for bit.
 */
#ifndef ASTDYN_FIT_PROFILE_HPP
#define ASTDYN_FIT_PROFILE_HPP

#include <string>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/core/IOCConfig.hpp"

namespace astdyn {

/// Sets every fit_* choice of @p config that the preset owns; the others
/// (arc, tolerance, station weights, STM) are left as they are.
void apply_fit_profile(FitProfile profile, AstDynConfig& config);

/// fit.profile, then the diffcorr.* keys of the fit choices over it: every
/// choice FitOptions holds. AstDynEngine::load_config() calls it.
void read_fit_choices(const core::IOCConfig& ioc, AstDynConfig& config);

/// "italoccult" or "legacy" (fit.profile, --fit-profile).
/// @throws std::invalid_argument for any other name.
[[nodiscard]] FitProfile fit_profile_named(const std::string& name);
[[nodiscard]] std::string name_of(FitProfile profile);

/// "off", "companion" or "archive" (diffcorr.gaia_fpr); "on" is archive.
/// @throws std::invalid_argument for any other name.
[[nodiscard]] GaiaFprSource gaia_fpr_source_named(const std::string& name);

/// Sets fit_catalog_debiasing (and the file) from diffcorr.catalog_debiasing:
/// "fcct14", "eggl2020", "none", or the path of a bias.dat (eggl2020).
void select_catalog_debiasing(const std::string& value, AstDynConfig& config);

}  // namespace astdyn

#endif  // ASTDYN_FIT_PROFILE_HPP

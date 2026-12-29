/**
 * @file ioccultcalc_fit.cpp
 * @brief Command-line options of the orbit fit: --fit-profile and one option
 *        per diffcorr.* choice; where the configuration file sets the
 *        same key, the file wins, as for every other option.
 */
#include "astdyn/FitProfile.hpp"
#include "ioccultcalc_parts.hpp"

#include <stdexcept>

namespace ioccultcalc {
namespace {

/// Option name and the diffcorr.* key it stands for, in help order.
void add_choice_options(po::options_description& desc) {
    desc.add_options()("gaia-fpr", po::value<std::string>(),
                       "Gaia FPR astrometry in the fit: archive, companion, "
                       "off (diffcorr.gaia_fpr)")(
        "gaia-fpr-cache", po::value<std::string>(),
        "cache of the downloaded Gaia FPR files (diffcorr.gaia_fpr_cache)")(
        "night-weighting", po::value<std::string>(),
        "night weights: jpl, veres, astdys, correlated "
        "(diffcorr.night_weighting)")(
        "station-floor", po::value<std::string>(),
        "station floor of the sigmas: on, off (diffcorr.station_floor)")(
        "station-weight-min", po::value<double>(),
        "smallest factor of the station weights: 1, 0.5 in 4.2.1 "
        "(diffcorr.station_weight_min)")(
        "catalog-debiasing", po::value<std::string>(),
        "eggl2020, fcct14, none or a bias.dat (diffcorr.catalog_debiasing)")(
        "fit-covariance", po::value<std::string>(),
        "fit covariance: jackknife, cr2, formal (diffcorr.covariance)")(
        "jackknife-min-groups", po::value<int>(),
        "fewer groups: formal covariance (diffcorr.jackknife_min_groups)");
}

void add_rejection_options(po::options_description& desc) {
    desc.add_options()("outlier-rejection", po::value<std::string>(),
                       "carpino, ramp (diffcorr.outlier_rejection)")(
        "carpino-keeps-gaia", po::value<std::string>(),
        "Gaia FPR never rejected by Carpino: on, off "
        "(diffcorr.carpino_keeps_gaia)")(
        "gaia-light-deflection", po::value<std::string>(),
        "Sun's deflection of the computed Gaia positions: on, off "
        "(diffcorr.gaia_light_deflection)")(
        "gaia-photocentre", po::value<std::string>(),
        "computed Gaia positions at the centre of light, from the diameter of "
        "--asteroid-info or else the measured one of allnum.db: on, off "
        "(diffcorr.gaia_photocentre)")(
        "group-weighting", po::value<std::string>(),
        "off, k, k_block, k_block_bias (diffcorr.group_weighting)");
}

bool is_on(const std::string& option, const std::string& value) {
    if (value == "on") return true;
    if (value == "off") return false;
    throw std::invalid_argument("--" + option + ": '" + value +
                                "' (on, off)");
}

/// Each option and the configuration key it stands for.
struct OptionKey {
    const char* option;
    const char* key;
};

constexpr OptionKey TEXT_OPTIONS[] = {
    {"fit-profile", "fit.profile"},
    {"gaia-fpr", "diffcorr.gaia_fpr"},
    {"gaia-fpr-cache", "diffcorr.gaia_fpr_cache"},
    {"night-weighting", "diffcorr.night_weighting"},
    {"catalog-debiasing", "diffcorr.catalog_debiasing"},
    {"fit-covariance", "diffcorr.covariance"},
    {"outlier-rejection", "diffcorr.outlier_rejection"},
    {"group-weighting", "diffcorr.group_weighting"}};

constexpr OptionKey SWITCH_OPTIONS[] = {
    {"station-floor", "diffcorr.station_floor"},
    {"carpino-keeps-gaia", "diffcorr.carpino_keeps_gaia"},
    {"gaia-light-deflection", "diffcorr.gaia_light_deflection"},
    {"gaia-photocentre", "diffcorr.gaia_photocentre"}};

constexpr OptionKey MIN_GROUPS = {"jackknife-min-groups",
                                  "diffcorr.jackknife_min_groups"};
constexpr OptionKey WEIGHT_MIN = {"station-weight-min",
                                  "diffcorr.station_weight_min"};

/// Writes @p value under @p key unless the file set it: the file wins, as
/// for every other option.
template <typename T>
void set_unless_in_file(core::IOCConfig& config, const char* key,
                        const T& value) {
    if (!config.has(key)) config.set(key, value);
}

/// The text options given; how many.
int add_text_options(const po::variables_map& vm, core::IOCConfig& config) {
    int given = 0;
    for (const auto& [option, key] : TEXT_OPTIONS) {
        if (!vm.count(option)) continue;
        ++given;
        set_unless_in_file(config, key, vm[option].as<std::string>());
    }
    return given;
}

/// The on/off options given; how many.
int add_switch_options(const po::variables_map& vm, core::IOCConfig& config) {
    int given = 0;
    for (const auto& [option, key] : SWITCH_OPTIONS) {
        if (!vm.count(option)) continue;
        ++given;
        set_unless_in_file(config, key,
                           is_on(option, vm[option].as<std::string>()));
    }
    return given;
}

/// The numeric option @p which, if given: 1, else 0.
template <typename T>
int add_number_option(const po::variables_map& vm, const OptionKey& which,
                      core::IOCConfig& config) {
    if (!vm.count(which.option)) return 0;
    set_unless_in_file(config, which.key, vm[which.option].as<T>());
    return 1;
}

}  // namespace

void add_fit_options(po::options_description& desc) {
    desc.add_options()("fit-profile", po::value<std::string>(),
                       "every choice of the orbit fit at once: italoccult "
                       "(default), legacy (release 4.2.1, and the star's "
                       "light deflection of 4.3.1); the options below "
                       "override it (fit.profile)");
    add_choice_options(desc);
    add_rejection_options(desc);
}

std::optional<FitOptions> requested_fit_options(
    const po::variables_map& vm, const core::IOCConfig& file_config,
    const AstDynConfig& config) {
    core::IOCConfig merged = file_config;
    const int given = add_text_options(vm, merged) +
                      add_switch_options(vm, merged) +
                      add_number_option<int>(vm, MIN_GROUPS, merged) +
                      add_number_option<double>(vm, WEIGHT_MIN, merged);
    if (given == 0) return std::nullopt;
    AstDynConfig chosen = config;
    read_fit_choices(merged, chosen);
    return fit_options_of(chosen);
}

}  // namespace ioccultcalc

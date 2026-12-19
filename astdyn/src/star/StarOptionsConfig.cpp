#include "astdyn/core/IOCConfig.hpp"
#include "astdyn/star/StarOptions.hpp"

namespace astdyn::star {
namespace {

void read_switches(const core::IOCConfig& config,
                   StarAnalysisOptions& options) {
    options.rotation_correction = config.get<bool>(
        "star.rotation_correction", options.rotation_correction);
    options.gaia_error_inflation = config.get<bool>(
        "star.gaia_error_inflation", options.gaia_error_inflation);
    options.inflate_unreliable = config.get<bool>(
        "star.inflate_unreliable", options.inflate_unreliable);
    options.catalog_comparison = config.get<bool>(
        "star.catalog_comparison", options.catalog_comparison);
}

}  // namespace

StarAnalysisOptions star_options_from(const core::IOCConfig& config) {
    StarAnalysisOptions options;
    read_switches(config, options);
    options.light_deflection = light_deflection_model_named(
        config.get<std::string>("star.light_deflection",
                                name_of(options.light_deflection)));
    options.diameter_source = diameter_source_named(config.get<std::string>(
        "star.diameter_source", name_of(options.diameter_source)));
    return options;
}

}  // namespace astdyn::star

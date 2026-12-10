/**
 * @file AstDysConfig.cpp
 * @brief JSON configuration file of the AstDyS orbit fitter.
 */

#include <fstream>
#include <nlohmann/json.hpp>
#include <stdexcept>

#include "AstDysConstants.hpp"
#include "AstDysFiles.hpp"

namespace astdyn::io::astdys {
namespace {

void apply_diffcorr(const nlohmann::json& settings, AstDynConfig& config) {
    if (settings.contains("max_iter") || settings.contains("max_iterations"))
        config.max_iterations = settings.value(
            "max_iter",
            settings.value("max_iterations", DEFAULT_MAX_ITERATIONS));
    if (settings.contains("convergence") ||
        settings.contains("convergence_threshold"))
        config.convergence_threshold = settings.value(
            "convergence", settings.value("convergence_threshold",
                                          DEFAULT_CONVERGENCE_THRESHOLD));
}

void apply_top_level(const nlohmann::json& settings, AstDynConfig& config) {
    if (settings.contains("max_iterations"))
        config.max_iterations = settings.at("max_iterations").get<int>();
    if (settings.contains("convergence_threshold"))
        config.convergence_threshold =
            settings.at("convergence_threshold").get<double>();
}

}  // namespace

std::ifstream open_config(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open JSON config file: " + filename);
    }
    return file;
}

void read_fit_config(std::istream& file, const std::string& filename,
                     AstDynConfig& config) {
    nlohmann::json settings;
    try {
        file >> settings;
    } catch (const nlohmann::json::exception&) {
        throw std::runtime_error("Failed to parse JSON config: " + filename);
    }
    if (settings.contains("diffcorr")) {
        apply_diffcorr(settings["diffcorr"], config);
    } else {
        apply_top_level(settings, config);
    }
}

}  // namespace astdyn::io::astdys

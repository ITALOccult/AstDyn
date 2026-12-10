/**
 * @file ConfiguratorLoading.cpp
 * @brief Configurator: settings from a JSON stream or string.
 */
#include "astdyn/core/Configurator.hpp"

#include <iostream>

namespace astdyn::core {

using json = nlohmann::json;

void Configurator::assign_settings(const json& j,
                                   ConfiguredSettings& settings) {
    settings.propagator = parsePropagatorSettings(j);
    settings.corrector = parseDifferentialCorrectorSettings(j);
    settings.gauss_iod = parseGaussIODSettings(j);
    settings.stm = parseSTMSettings(j);
}

void Configurator::loadFromStream(std::istream& is,
                                  ConfiguredSettings& settings) {
    json j;
    try {
        is >> j;
        assign_settings(j, settings);
    } catch (const json::parse_error& e) {
        std::cerr << "Configurator parse error: " << e.what() << '\n';
    }
}

void Configurator::loadFromString(const std::string& json_string,
                                  ConfiguredSettings& settings) {
    json j;
    try {
        j = json::parse(json_string);
        assign_settings(j, settings);
    } catch (const json::parse_error& e) {
        std::cerr << "Configurator parse error: " << e.what() << '\n';
    }
}

}  // namespace astdyn::core

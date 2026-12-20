#include "astdyn/star/StarOptions.hpp"

#include <array>
#include <stdexcept>
#include <utility>

namespace astdyn::star {
namespace {

using DeflectionName = std::pair<LightDeflectionModel, const char*>;
using DiameterName = std::pair<DiameterSource, const char*>;

constexpr auto DEFLECTION_NAMES = std::to_array<DeflectionName>(
    {{LightDeflectionModel::none, "none"},
     {LightDeflectionModel::star, "star"},
     {LightDeflectionModel::differential, "differential"},
     {LightDeflectionModel::owc, "owc"},
     {LightDeflectionModel::occult, "occult"}});

constexpr auto DIAMETER_NAMES = std::to_array<DiameterName>(
    {{DiameterSource::automatic, "auto"},
     {DiameterSource::csv, "csv"},
     {DiameterSource::flame, "flame"},
     {DiameterSource::gspphot, "gspphot"},
     {DiameterSource::none, "none"}});

template <typename Value, typename Names>
Value value_named(const Names& names, const std::string& name,
                  const std::string& key) {
    for (const auto& [value, text] : names)
        if (name == text) return value;
    std::string known;
    for (const auto& entry : names) known += std::string(" ") + entry.second;
    throw std::invalid_argument(key + ": '" + name + "' is not one of" +
                                known);
}

template <typename Value, typename Names>
std::string text_of(const Names& names, Value value) {
    for (const auto& [entry, text] : names)
        if (entry == value) return text;
    return {};
}

}  // namespace

LightDeflectionModel light_deflection_model_named(const std::string& name) {
    return value_named<LightDeflectionModel>(DEFLECTION_NAMES, name,
                                             "star.light_deflection");
}

std::string name_of(LightDeflectionModel model) {
    return text_of(DEFLECTION_NAMES, model);
}

DiameterSource diameter_source_named(const std::string& name) {
    return value_named<DiameterSource>(DIAMETER_NAMES, name,
                                       "star.diameter_source");
}

std::string name_of(DiameterSource source) {
    return text_of(DIAMETER_NAMES, source);
}

bool is_asteroid_place_deflected(LightDeflectionModel model) {
    return model != LightDeflectionModel::occult;
}

}  // namespace astdyn::star

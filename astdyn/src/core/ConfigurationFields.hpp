/**
 * @file ConfigurationFields.hpp
 * @brief Reading optional fields of a JSON configuration.
 */
#ifndef ASTDYN_SRC_CORE_CONFIGURATION_FIELDS_HPP
#define ASTDYN_SRC_CORE_CONFIGURATION_FIELDS_HPP

#include <nlohmann/json.hpp>

namespace astdyn::core {

/// Sets field from obj[key] when the key is present; keeps it otherwise.
template <typename T>
void read_field(const nlohmann::json& obj, const char* key, T& field) {
    if (obj.contains(key)) field = obj[key].get<T>();
}

}  // namespace astdyn::core

#endif  // ASTDYN_SRC_CORE_CONFIGURATION_FIELDS_HPP

#ifndef ASTDYN_CORE_IOCCONFIG_HPP
#define ASTDYN_CORE_IOCCONFIG_HPP

#include "astdyn/core/ConfigDefaults.hpp"
#include <string>
#include <vector>
#include <map>
#include <variant>
#include <optional>
#include <nlohmann/json.hpp>

namespace astdyn::core {

/** @brief The configuration values, reached by dotted path. */
class ConfigTree {
public:
    using ConfigValue =
        std::variant<std::string, double, int, bool, nlohmann::json>;

    /**
     * @brief Get value with path-style key (e.g., "integrator.step_size")
     */
    template <typename T>
    T get(const std::string& path, const T& default_value) const {
        const nlohmann::json* node = find_node(path);
        if (!node || node->is_null()) {
            return default_value;
        }
        try {
            if constexpr (std::is_same_v<T, std::string>) {
                if (node->is_number()) {
                    return node->dump();
                }
            }
            return node->get<T>();
        } catch (...) {
            return default_value;
        }
    }

    /**
     * @brief Check if a key exists
     */
    bool has(const std::string& path) const;

    /**
     * @brief Nomi delle chiavi contenute in un blocco.
     *
     * Serve per i blocchi a chiavi variabili, dove i nomi non sono noti in
     * anticipo: per esempio `system_bodies`, che elenca i corpi di un sistema
     * multiplo. Restituisce un elenco vuoto se il percorso non esiste o non
     * corrisponde a un oggetto.
     */
    std::vector<std::string> get_keys(const std::string& path) const;

    /**
     * @brief Set value for a specific path
     */
    template <typename T>
    void set(const std::string& path, const T& value) {
        *created_node(path) = value;
    }

    /**
     * @brief Access internal JSON data
     */
    const nlohmann::json& data() const { return data_; }

protected:
    nlohmann::json data_ = nlohmann::json::object();

    // Helper for hierarchical access
    nlohmann::json* created_node(const std::string& path);
    const nlohmann::json* find_node(const std::string& path) const;
};

/**
 * @brief Advanced configuration manager supporting JSON, YAML, and OOP-style
 * formats. Designed after IOC_Config pattern.
 */
class IOCConfig : public ConfigTree {
public:
    IOCConfig() = default;

    /**
     * @brief Load from file (auto-detects format)
     */
    bool load(const std::string& filename);

    /**
     * @brief Load from JSON format
     */
    bool load_json(const std::string& filename);

    /**
     * @brief Load a real YAML file.
     *
     * Was a misnomer: the previous load_yaml() parsed OrbFit's OOP format
     * (key = value, brace scopes) and quietly ignored anything written as
     * actual YAML, returning true with an empty configuration -- so the program
     * ran on defaults while appearing to have read the file. Real YAML now.
     */
    bool load_yaml(const std::string& filename);

    /// Parse a YAML string. Throws on malformed input rather than half-reading
    /// it.
    bool load_yaml_string(const std::string& content);

    /**
     * @brief Clear all data
     */
    void clear() { data_ = nlohmann::json::object(); }

    /**
     * @brief Export current config as JSON string
     */
    std::string to_json_string(int indent = CONFIG_JSON_INDENT) const;
};

}  // namespace astdyn::core

#endif  // ASTDYN_CORE_IOCCONFIG_HPP

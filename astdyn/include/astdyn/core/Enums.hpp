#ifndef ASTDYN_CORE_ENUMS_HPP
#define ASTDYN_CORE_ENUMS_HPP

#include <map>
#include <string>

namespace astdyn {

/**
 * @brief Supported Numerical Integrators
 */
enum class IntegratorType {
    RK4,    ///< Runge-Kutta 4th Order (Fixed Step)
    RKF78,  ///< Runge-Kutta-Fehlberg 7/8 (Adaptive)
    SABA4,  ///< Symplectic SABA4 (Yoshida-based)
    AAS,    ///< Adaptive Symplectic (AstDyn Precision-based)
    GAUSS,  ///< Gauss-Jackson (Legacy/Specialized)
    RADAU,  ///< Radau-IIA (Implicit for stiff problems)
    GRKN64  ///< Generalized Runge-Kutta-Nyström 6(4)6FM87 (Adaptive)
};

/**
 * @brief Ephemeris Data Sources
 */
enum class EphemerisType {
    Analytical,  ///< Two-body or simple analytical models (Deprecated for high
                 ///< precision)
    DE441,       ///< JPL DE441 (Native binary provider)
    CUSTOM       ///< User-defined provider
};

/**
 * @brief Helper to convert string to IntegratorType (for IO/Config)
 */
inline IntegratorType string_to_integrator(const std::string& s) {
    static const std::map<std::string, IntegratorType> by_name = {
        {"AAS", IntegratorType::AAS},       {"RKF78", IntegratorType::RKF78},
        {"SABA4", IntegratorType::SABA4},   {"RK4", IntegratorType::RK4},
        {"GAUSS", IntegratorType::GAUSS},   {"RADAU", IntegratorType::RADAU},
        {"GRKN64", IntegratorType::GRKN64}, {"GRKN", IntegratorType::GRKN64}};
    const auto found = by_name.find(s);
    return found == by_name.end() ? IntegratorType::RK4 : found->second;
}

/**
 * @brief Helper to convert string to EphemerisType
 */
inline EphemerisType string_to_ephemeris(const std::string& s) {
    if (s == "DE441") return EphemerisType::DE441;
    if (s == "Analytical") return EphemerisType::Analytical;
    return EphemerisType::DE441;
}

}  // namespace astdyn

#endif  // ASTDYN_CORE_ENUMS_HPP

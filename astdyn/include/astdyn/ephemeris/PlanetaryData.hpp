/**
 * @file PlanetaryData.hpp
 * @brief Planetary masses, radii, and physical constants
 * @date 2025-11-23
 */

#ifndef ASTDYN_PLANETARY_DATA_HPP
#define ASTDYN_PLANETARY_DATA_HPP

#include <cmath>
#include <array>
#include <vector>
#include <string>
#include <map>
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/ephemeris/PlanetaryBodyTable.hpp"

namespace astdyn::ephemeris {

/**
 * @brief Physical and orbital data for a celestial body
 */
struct PlanetaryBody {
    std::string name;
    double gm;               ///< Gravitational parameter GM [km³/s²]
    double radius;           ///< Mean radius [km]
    double mass;             ///< Mass [kg]
    double semi_major_axis;  ///< Mean orbital semi-major axis [AU]
    double period;           ///< Orbital period [days]
};

/**
 * @brief Planetary data repository
 */
class PlanetaryData {
public:
    // ========================================================================
    // Gravitational Parameters (GM) [km³/s²]
    // ========================================================================

    // The single GM table is in core/Constants.hpp (JPL DE440, system values).
    // Until 2026-12-06 this class had its own table: Saturn, Uranus and Neptune
    // from another ephemeris and Mars without its satellites (up to 1.3e-6).
    static constexpr double GM_SUN = constants::GM_SUN;  ///< Sun
    static constexpr double GM_MERCURY =
        constants::GM_MERCURY;                               ///< Mercury system
    static constexpr double GM_VENUS = constants::GM_VENUS;  ///< Venus
    static constexpr double GM_EARTH = constants::GM_EARTH;  ///< Earth
    static constexpr double GM_MARS = constants::GM_MARS;    ///< Mars system
    static constexpr double GM_JUPITER =
        constants::GM_JUPITER;  ///< Jupiter system
    static constexpr double GM_SATURN =
        constants::GM_SATURN;  ///< Saturn system
    static constexpr double GM_URANUS =
        constants::GM_URANUS;  ///< Uranus system
    static constexpr double GM_NEPTUNE =
        constants::GM_NEPTUNE;                               ///< Neptune system
    static constexpr double GM_PLUTO = constants::GM_PLUTO;  ///< Pluto system
    static constexpr double GM_MOON = constants::GM_MOON;    ///< Moon

    // ========================================================================
    // Mean Radii [km]
    // ========================================================================

    static constexpr double RADIUS_SUN = MEAN_RADIUS_SUN_KM;  ///< Sun
    static constexpr double RADIUS_MERCURY =
        MEAN_RADIUS_MERCURY_KM;                                   ///< Mercury
    static constexpr double RADIUS_VENUS = MEAN_RADIUS_VENUS_KM;  ///< Venus
    static constexpr double RADIUS_EARTH = MEAN_RADIUS_EARTH_KM;  ///< Earth
    static constexpr double RADIUS_MARS = MEAN_RADIUS_MARS_KM;    ///< Mars
    static constexpr double RADIUS_JUPITER =
        MEAN_RADIUS_JUPITER_KM;                                     ///< Jupiter
    static constexpr double RADIUS_SATURN = MEAN_RADIUS_SATURN_KM;  ///< Saturn
    static constexpr double RADIUS_URANUS = MEAN_RADIUS_URANUS_KM;  ///< Uranus
    static constexpr double RADIUS_NEPTUNE =
        MEAN_RADIUS_NEPTUNE_KM;                                   ///< Neptune
    static constexpr double RADIUS_PLUTO = MEAN_RADIUS_PLUTO_KM;  ///< Pluto
    static constexpr double RADIUS_MOON = MEAN_RADIUS_MOON_KM;    ///< Moon

    // ========================================================================
    // Masses [kg]
    // ========================================================================

    static constexpr double MASS_SUN = MASS_SUN_KG;          ///< Sun
    static constexpr double MASS_MERCURY = MASS_MERCURY_KG;  ///< Mercury
    static constexpr double MASS_VENUS = MASS_VENUS_KG;      ///< Venus
    static constexpr double MASS_EARTH = MASS_EARTH_KG;      ///< Earth
    static constexpr double MASS_MARS = MASS_MARS_KG;        ///< Mars
    static constexpr double MASS_JUPITER = MASS_JUPITER_KG;  ///< Jupiter
    static constexpr double MASS_SATURN = MASS_SATURN_KG;    ///< Saturn
    static constexpr double MASS_URANUS = MASS_URANUS_KG;    ///< Uranus
    static constexpr double MASS_NEPTUNE = MASS_NEPTUNE_KG;  ///< Neptune
    static constexpr double MASS_PLUTO = MASS_PLUTO_KG;      ///< Pluto
    static constexpr double MASS_MOON = MASS_MOON_KG;        ///< Moon

    // ========================================================================
    // Helper Functions
    // ========================================================================

    static double getGM(CelestialBody body) {
        const BodyConstants* c = find_constants(body);
        return c ? c->gm_km3_s2 : 0.0;
    }

    static double getRadius(CelestialBody body) {
        const BodyConstants* c = find_constants(body);
        return c ? c->mean_radius_km : 0.0;
    }

    static std::string getName(CelestialBody body) {
        const BodyConstants* c = find_constants(body);
        return c ? c->name : "Unknown";
    }

    /**
     * @brief Get mass of celestial body [kg]
     */
    static double getMass(CelestialBody body) {
        const BodyConstants* c = find_constants(body);
        return c ? c->mass_kg : 0.0;
    }

    /**
     * @brief Get full planetary data structure
     */
    static PlanetaryBody getBodyData(CelestialBody body);

private:
    /// Entry of @p body in BODY_CONSTANTS, or nullptr.
    static const BodyConstants* find_constants(CelestialBody body) {
        for (const auto& c : BODY_CONSTANTS)
            if (c.body == body) return &c;
        return nullptr;
    }
};

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_PLANETARY_DATA_HPP

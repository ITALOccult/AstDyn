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

    static constexpr double RADIUS_SUN = 695700.0;     ///< Sun
    static constexpr double RADIUS_MERCURY = 2439.7;   ///< Mercury
    static constexpr double RADIUS_VENUS = 6051.8;     ///< Venus
    static constexpr double RADIUS_EARTH = 6371.0084;  ///< Earth
    static constexpr double RADIUS_MARS = 3389.5;      ///< Mars
    static constexpr double RADIUS_JUPITER = 69911.0;  ///< Jupiter
    static constexpr double RADIUS_SATURN = 58232.0;   ///< Saturn
    static constexpr double RADIUS_URANUS = 25362.0;   ///< Uranus
    static constexpr double RADIUS_NEPTUNE = 24622.0;  ///< Neptune
    static constexpr double RADIUS_PLUTO = 1188.3;     ///< Pluto
    static constexpr double RADIUS_MOON = 1737.4;      ///< Moon

    // ========================================================================
    // Masses [kg]
    // ========================================================================

    static constexpr double MASS_SUN = 1.98847e30;      ///< Sun
    static constexpr double MASS_MERCURY = 3.30110e23;  ///< Mercury
    static constexpr double MASS_VENUS = 4.86732e24;    ///< Venus
    static constexpr double MASS_EARTH = 5.97217e24;    ///< Earth
    static constexpr double MASS_MARS = 6.41693e23;     ///< Mars
    static constexpr double MASS_JUPITER = 1.89813e27;  ///< Jupiter
    static constexpr double MASS_SATURN = 5.68319e26;   ///< Saturn
    static constexpr double MASS_URANUS = 8.68103e25;   ///< Uranus
    static constexpr double MASS_NEPTUNE = 1.02410e26;  ///< Neptune
    static constexpr double MASS_PLUTO = 1.46000e22;    ///< Pluto
    static constexpr double MASS_MOON = 7.34630e22;     ///< Moon

    // ========================================================================
    // Helper Functions
    // ========================================================================

    static double getGM(CelestialBody body) {
        switch (body) {
            case CelestialBody::SUN:
                return GM_SUN;
            case CelestialBody::MERCURY:
                return GM_MERCURY;
            case CelestialBody::VENUS:
                return GM_VENUS;
            case CelestialBody::EARTH:
                return GM_EARTH;
            case CelestialBody::MARS:
                return GM_MARS;
            case CelestialBody::JUPITER:
                return GM_JUPITER;
            case CelestialBody::SATURN:
                return GM_SATURN;
            case CelestialBody::URANUS:
                return GM_URANUS;
            case CelestialBody::NEPTUNE:
                return GM_NEPTUNE;
            case CelestialBody::PLUTO:
                return GM_PLUTO;
            case CelestialBody::MOON:
                return GM_MOON;
            default:
                return 0.0;
        }
    }

    static double getRadius(CelestialBody body) {
        switch (body) {
            case CelestialBody::SUN:
                return RADIUS_SUN;
            case CelestialBody::MERCURY:
                return RADIUS_MERCURY;
            case CelestialBody::VENUS:
                return RADIUS_VENUS;
            case CelestialBody::EARTH:
                return RADIUS_EARTH;
            case CelestialBody::MARS:
                return RADIUS_MARS;
            case CelestialBody::JUPITER:
                return RADIUS_JUPITER;
            case CelestialBody::SATURN:
                return RADIUS_SATURN;
            case CelestialBody::URANUS:
                return RADIUS_URANUS;
            case CelestialBody::NEPTUNE:
                return RADIUS_NEPTUNE;
            case CelestialBody::PLUTO:
                return RADIUS_PLUTO;
            case CelestialBody::MOON:
                return RADIUS_MOON;
            default:
                return 0.0;
        }
    }

    static std::string getName(CelestialBody body) {
        switch (body) {
            case CelestialBody::SUN:
                return "Sun";
            case CelestialBody::MERCURY:
                return "Mercury";
            case CelestialBody::VENUS:
                return "Venus";
            case CelestialBody::EARTH:
                return "Earth";
            case CelestialBody::MARS:
                return "Mars";
            case CelestialBody::JUPITER:
                return "Jupiter";
            case CelestialBody::SATURN:
                return "Saturn";
            case CelestialBody::URANUS:
                return "Uranus";
            case CelestialBody::NEPTUNE:
                return "Neptune";
            case CelestialBody::PLUTO:
                return "Pluto";
            case CelestialBody::MOON:
                return "Moon";
            default:
                return "Unknown";
        }
    }

    /**
     * @brief Get mass of celestial body [kg]
     */
    static double getMass(CelestialBody body) {
        switch (body) {
            case CelestialBody::SUN:
                return MASS_SUN;
            case CelestialBody::MERCURY:
                return MASS_MERCURY;
            case CelestialBody::VENUS:
                return MASS_VENUS;
            case CelestialBody::EARTH:
                return MASS_EARTH;
            case CelestialBody::MARS:
                return MASS_MARS;
            case CelestialBody::JUPITER:
                return MASS_JUPITER;
            case CelestialBody::SATURN:
                return MASS_SATURN;
            case CelestialBody::URANUS:
                return MASS_URANUS;
            case CelestialBody::NEPTUNE:
                return MASS_NEPTUNE;
            case CelestialBody::PLUTO:
                return MASS_PLUTO;
            case CelestialBody::MOON:
                return MASS_MOON;
            default:
                return 0.0;
        }
    }

    /**
     * @brief Get full planetary data structure
     */
    static PlanetaryBody getBodyData(CelestialBody body);
};

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_PLANETARY_DATA_HPP

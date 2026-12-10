/**
 * @file PlanetaryBodyTable.hpp
 * @brief Name, GM, mean radius and mass of the major bodies.
 *
 * GM values come from core/Constants.hpp (JPL DE440, system values).
 */
#ifndef ASTDYN_EPHEMERIS_PLANETARY_BODY_TABLE_HPP
#define ASTDYN_EPHEMERIS_PLANETARY_BODY_TABLE_HPP

#include <array>

#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"

namespace astdyn::ephemeris {

// Mean radii [km]
inline constexpr double MEAN_RADIUS_SUN_KM = 695700.0;
inline constexpr double MEAN_RADIUS_MERCURY_KM = 2439.7;
inline constexpr double MEAN_RADIUS_VENUS_KM = 6051.8;
inline constexpr double MEAN_RADIUS_EARTH_KM = 6371.0084;
inline constexpr double MEAN_RADIUS_MARS_KM = 3389.5;
inline constexpr double MEAN_RADIUS_JUPITER_KM = 69911.0;
inline constexpr double MEAN_RADIUS_SATURN_KM = 58232.0;
inline constexpr double MEAN_RADIUS_URANUS_KM = 25362.0;
inline constexpr double MEAN_RADIUS_NEPTUNE_KM = 24622.0;
inline constexpr double MEAN_RADIUS_PLUTO_KM = 1188.3;
inline constexpr double MEAN_RADIUS_MOON_KM = 1737.4;

// Masses [kg]
inline constexpr double MASS_SUN_KG = 1.98847e30;
inline constexpr double MASS_MERCURY_KG = 3.30110e23;
inline constexpr double MASS_VENUS_KG = 4.86732e24;
inline constexpr double MASS_EARTH_KG = 5.97217e24;
inline constexpr double MASS_MARS_KG = 6.41693e23;
inline constexpr double MASS_JUPITER_KG = 1.89813e27;
inline constexpr double MASS_SATURN_KG = 5.68319e26;
inline constexpr double MASS_URANUS_KG = 8.68103e25;
inline constexpr double MASS_NEPTUNE_KG = 1.02410e26;
inline constexpr double MASS_PLUTO_KG = 1.46000e22;
inline constexpr double MASS_MOON_KG = 7.34630e22;

/// Physical constants of one body.
struct BodyConstants {
    CelestialBody body;
    const char* name;
    double gm_km3_s2;
    double mean_radius_km;
    double mass_kg;
};

/// Bodies with known constants; any other body gets "Unknown" and zeros.
inline constexpr std::array<BodyConstants, 11> BODY_CONSTANTS{{
    {CelestialBody::SUN, "Sun", constants::GM_SUN, MEAN_RADIUS_SUN_KM,
     MASS_SUN_KG},
    {CelestialBody::MERCURY, "Mercury", constants::GM_MERCURY,
     MEAN_RADIUS_MERCURY_KM, MASS_MERCURY_KG},
    {CelestialBody::VENUS, "Venus", constants::GM_VENUS, MEAN_RADIUS_VENUS_KM,
     MASS_VENUS_KG},
    {CelestialBody::EARTH, "Earth", constants::GM_EARTH, MEAN_RADIUS_EARTH_KM,
     MASS_EARTH_KG},
    {CelestialBody::MARS, "Mars", constants::GM_MARS, MEAN_RADIUS_MARS_KM,
     MASS_MARS_KG},
    {CelestialBody::JUPITER, "Jupiter", constants::GM_JUPITER,
     MEAN_RADIUS_JUPITER_KM, MASS_JUPITER_KG},
    {CelestialBody::SATURN, "Saturn", constants::GM_SATURN,
     MEAN_RADIUS_SATURN_KM, MASS_SATURN_KG},
    {CelestialBody::URANUS, "Uranus", constants::GM_URANUS,
     MEAN_RADIUS_URANUS_KM, MASS_URANUS_KG},
    {CelestialBody::NEPTUNE, "Neptune", constants::GM_NEPTUNE,
     MEAN_RADIUS_NEPTUNE_KM, MASS_NEPTUNE_KG},
    {CelestialBody::PLUTO, "Pluto", constants::GM_PLUTO, MEAN_RADIUS_PLUTO_KM,
     MASS_PLUTO_KG},
    {CelestialBody::MOON, "Moon", constants::GM_MOON, MEAN_RADIUS_MOON_KM,
     MASS_MOON_KG},
}};

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_EPHEMERIS_PLANETARY_BODY_TABLE_HPP

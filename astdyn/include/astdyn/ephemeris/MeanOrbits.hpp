/**
 * @file MeanOrbits.hpp
 * @brief Mean orbital semi-major axes and periods of the major bodies.
 *
 * Source: JPL Horizons, epoch J2000.0.
 */
#ifndef ASTDYN_EPHEMERIS_MEAN_ORBITS_HPP
#define ASTDYN_EPHEMERIS_MEAN_ORBITS_HPP

#include <array>

#include "astdyn/ephemeris/CelestialBody.hpp"

namespace astdyn::ephemeris {

/// Mean orbit of a body around its primary.
struct MeanOrbit {
    CelestialBody body;
    double semi_major_axis_au;
    double period_days;
};

/// Bodies with a known mean orbit; every other body gets zeros.
inline constexpr std::array<MeanOrbit, 10> MEAN_ORBITS{{
    {CelestialBody::MERCURY, 0.38709927, 87.9691},
    {CelestialBody::VENUS, 0.72333566, 224.701},
    {CelestialBody::EARTH, 1.00000261, 365.256},
    {CelestialBody::MARS, 1.52371034, 686.980},
    {CelestialBody::JUPITER, 5.20288700, 4332.59},
    {CelestialBody::SATURN, 9.53667594, 10759.22},
    {CelestialBody::URANUS, 19.18916464, 30685.4},
    {CelestialBody::NEPTUNE, 30.06992276, 60189.0},
    {CelestialBody::PLUTO, 39.48211675, 90560.0},
    // ~384,400 km in AU; sidereal month
    {CelestialBody::MOON, 0.00256955529, 27.321661},
}};

}  // namespace astdyn::ephemeris

#endif  // ASTDYN_EPHEMERIS_MEAN_ORBITS_HPP

#pragma once
/// Fixed choices of the close approach search and the J2000 mean orbits
/// of the planets for the MOID.

#include <array>
#include <cmath>

#include "astdyn/close_approach/CloseApproachConstants.hpp"

namespace astdyn::close_approach::search {

/// Golden-section ratio of the time refinement.
inline const double GOLDEN_RATIO = (1.0 + std::sqrt(5.0)) / 2.0;
/// Step of the coarse search [days].
inline constexpr double SEARCH_STEP_DAYS = 1.0;
/// Bodies searched when the settings name none.
inline constexpr std::array<BodyType, 8> ALL_PLANETS{
    BodyType::MERCURY, BodyType::VENUS,  BodyType::EARTH,  BodyType::MARS,
    BodyType::JUPITER, BodyType::SATURN, BodyType::URANUS, BodyType::NEPTUNE};

/// Below these the b-plane is undefined (no relative motion, radial
/// approach); below the last the reference axis is too close to Z.
inline constexpr double MIN_RELATIVE_SPEED = 1e-10;
inline constexpr double MIN_ANGULAR_MOMENTUM = 1e-10;
inline constexpr double MIN_AXIS_CROSS_NORM = 1e-4;
inline constexpr double METERS_PER_KM = 1000.0;

/// MOID: 72 x 72 coarse grid (5 deg), then +-12 steps of 2.5/12 deg.
inline constexpr int MOID_COARSE_STEPS = 72;
inline constexpr int MOID_FINE_STEPS = 12;
inline constexpr double MOID_FINE_WIDTH_DEG = 5.0;
inline constexpr double MOID_NO_DISTANCE_SQ = 1e30;

/// J2000 mean orbit of a planet: eccentricity, inclination [deg], node and
/// longitude of perihelion [deg] (JPL "Approximate Positions of the
/// Planets", Table 1).
struct PlanetMeanOrbit {
    BodyType body;
    double eccentricity;
    double inclination_deg;
    double node_deg;
    double perihelion_longitude_deg;
};

inline constexpr std::array<PlanetMeanOrbit, 8> PLANET_MEAN_ORBITS{{
    {BodyType::MERCURY, 0.2056, 7.005, 48.33076593, 77.45779628},
    {BodyType::VENUS, 0.0068, 3.394, 76.67984255, 131.60246718},
    {BodyType::EARTH, 0.0167, 0.000, 0.0, 102.93768193},
    {BodyType::MARS, 0.0934, 1.850, 49.55953891, -23.94362959},
    {BodyType::JUPITER, 0.0485, 1.303, 100.47390909, 14.72847983},
    {BodyType::SATURN, 0.0555, 2.489, 113.66242448, 92.59887831},
    {BodyType::URANUS, 0.0469, 0.773, 74.01692503, 170.9542763},
    {BodyType::NEPTUNE, 0.0090, 1.770, 131.78422574, 44.96476227},
}};

}  // namespace astdyn::close_approach::search

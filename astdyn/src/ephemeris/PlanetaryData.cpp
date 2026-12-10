/**
 * @file PlanetaryData.cpp
 * @brief Implementation of planetary data functions
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include "astdyn/ephemeris/PlanetaryData.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/ephemeris/MeanOrbits.hpp"

namespace astdyn {
namespace ephemeris {

PlanetaryBody PlanetaryData::getBodyData(CelestialBody body) {
    PlanetaryBody data;
    data.name = getName(body);
    data.gm = getGM(body);
    data.radius = getRadius(body);
    data.mass = getMass(body);

    data.semi_major_axis = 0.0;
    data.period = 0.0;
    for (const auto& orbit : MEAN_ORBITS) {
        if (orbit.body != body) continue;
        data.semi_major_axis = orbit.semi_major_axis_au;
        data.period = orbit.period_days;
    }

    return data;
}

}  // namespace ephemeris
}  // namespace astdyn

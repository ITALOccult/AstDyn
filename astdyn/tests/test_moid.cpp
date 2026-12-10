/**
 * @file test_moid.cpp
 * @brief MOID against the mean planetary orbits.
 */
#include <gtest/gtest.h>

#include "astdyn/close_approach/CloseApproach.hpp"
#include "astdyn/core/Constants.hpp"

using namespace astdyn;
using close_approach::BodyType;
using close_approach::MOIDCalculator;

namespace {

constexpr double DEG = constants::PI / 180.0;
constexpr double AU_M = constants::AU * 1000.0;

/// Earth's J2000 mean orbit (JPL "Approximate Positions of the Planets",
/// Table 1, EM barycentre) with the eccentricity and inclination of the
/// MOID table.
propagation::KeplerianElements earth_mean_orbit() {
    propagation::KeplerianElements el;
    el.epoch = time::EpochTDB::from_mjd(51544.5);
    el.semi_major_axis = 1.00000261;
    el.eccentricity = 0.0167;
    el.inclination = 0.0;
    el.longitude_ascending_node = 0.0;
    el.argument_perihelion = 102.93768193 * DEG;
    el.mean_anomaly = 0.0;
    return el;
}

}  // namespace

// The planet's mean orbit must include its node and perihelion: an orbit that
// coincides with Earth's has MOID zero. In v3.1.1 the planet's node,
// perihelion and mean anomaly were left uninitialised.
TEST(Moid, OrbitOnTheEarthMeanOrbitHasZeroMoid) {
    const double moid_m =
        MOIDCalculator::compute_moid(earth_mean_orbit(), BodyType::EARTH);
    EXPECT_LT(moid_m, 1e-4 * AU_M);
}

// A circular coplanar orbit at 1.2 AU passes closest to Earth's mean orbit
// at Earth's aphelion: MOID = 1.2 - a(1 + e).
TEST(Moid, CircularOrbitOutsideEarthIsClosestAtAphelion) {
    auto el = earth_mean_orbit();
    el.semi_major_axis = 1.2;
    el.eccentricity = 0.0;
    const double moid_m = MOIDCalculator::compute_moid(el, BodyType::EARTH);
    const double expected_au = 1.2 - 1.00000261 * (1.0 + 0.0167);
    EXPECT_NEAR(moid_m / AU_M, expected_au, 1e-4);
}

// Bodies without a row in the mean-orbit table (the Moon) get a circular
// orbit in the ecliptic at their PlanetaryData semi-major axis. In v3.1.1
// their eccentricity and inclination were left uninitialised, and
// BodyType::MOON (10) was cast to CelestialBody 10, the Sun.
TEST(Moid, BodyWithoutMeanOrbitIsCircularAndEcliptic) {
    auto object = earth_mean_orbit();
    object.semi_major_axis = 1.3;
    object.inclination = 4.0 * DEG;
    propagation::KeplerianElements moon;
    moon.epoch = time::EpochTDB::from_mjd(constants::MJD2000);
    moon.gravitational_parameter = constants::GMS;
    moon.semi_major_axis =
        ephemeris::PlanetaryData::getBodyData(ephemeris::CelestialBody::MOON)
            .semi_major_axis;
    moon.eccentricity = 0.0;
    moon.inclination = 0.0;
    moon.longitude_ascending_node = 0.0;
    moon.argument_perihelion = 0.0;
    moon.mean_anomaly = 0.0;
    EXPECT_EQ(MOIDCalculator::compute_moid(object, BodyType::MOON),
              MOIDCalculator::compute_moid(object, moon));
}

TEST(Moid, MoonIsTheMoonInTheEphemeris) {
    using ephemeris::CelestialBody;
    EXPECT_EQ(close_approach::celestial_body_of(BodyType::MOON),
              CelestialBody::MOON);
    EXPECT_EQ(close_approach::celestial_body_of(BodyType::MARS),
              CelestialBody::MARS);
    EXPECT_EQ(close_approach::body_type_of(CelestialBody::MOON),
              BodyType::MOON);
    EXPECT_EQ(close_approach::body_type_of(CelestialBody::EARTH),
              BodyType::EARTH);
    EXPECT_FALSE(close_approach::body_type_of(CelestialBody::SUN));
}

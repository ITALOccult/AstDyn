/**
 * @file test_planet_switches.cpp
 * @brief The perturb_* flags of PropagatorSettings switch single planets on
 *        and off in ForceField.
 *
 * Up to 4.2.1 the flags were read from the configuration and used by the
 * analytical STM partials, but ForceField summed all eight planets anyway:
 * switching a planet off changed the partials and not the orbit.
 */

#include <gtest/gtest.h>

#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/propagation/ForceField.hpp>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>

using namespace astdyn;
using propagation::ForceField;
using propagation::PropagatorSettings;

namespace {

std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris() {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good()) return nullptr;
    return std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
}

PropagatorSettings planets_only() {
    PropagatorSettings settings;
    settings.include_moon = false;
    settings.include_asteroids = false;
    settings.include_relativity = false;
    settings.include_earth_j2 = false;
    settings.include_sun_j2 = false;
    return settings;
}

void switch_all_planets_off(PropagatorSettings& s) {
    s.perturb_mercury = s.perturb_venus = s.perturb_earth = false;
    s.perturb_mars = s.perturb_jupiter = s.perturb_saturn = false;
    s.perturb_uranus = s.perturb_neptune = false;
}

Eigen::Vector3d acceleration(const PropagatorSettings& settings,
                             const std::shared_ptr<
                                 ephemeris::PlanetaryEphemeris>& ephemeris) {
    const ForceField field(settings, ephemeris);
    return field.total_acceleration(time::EpochTDB::from_mjd(61000.0),
                                    {2.1, -1.3, 0.2}, {0.004, 0.009, 0.001});
}

}  // namespace

TEST(PlanetSwitches, AllPlanetsOffEqualsNoPlanets) {
    const auto ephemeris = planetary_ephemeris();
    if (!ephemeris) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto switched_off = planets_only();
    switch_all_planets_off(switched_off);
    auto no_planets = planets_only();
    no_planets.include_planets = false;
    EXPECT_EQ(acceleration(switched_off, ephemeris),
              acceleration(no_planets, ephemeris));
}

TEST(PlanetSwitches, JupiterOffRemovesOnlyJupiter) {
    const auto ephemeris = planetary_ephemeris();
    if (!ephemeris) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto all = planets_only();
    auto no_jupiter = planets_only();
    no_jupiter.perturb_jupiter = false;
    auto jupiter_only = planets_only();
    switch_all_planets_off(jupiter_only);
    jupiter_only.perturb_jupiter = true;
    auto none = planets_only();
    switch_all_planets_off(none);
    const Eigen::Vector3d jupiter_term =
        acceleration(all, ephemeris) - acceleration(no_jupiter, ephemeris);
    const Eigen::Vector3d expected =
        acceleration(jupiter_only, ephemeris) - acceleration(none, ephemeris);
    ASSERT_GT(expected.norm(), 0.0);
    EXPECT_LT((jupiter_term - expected).norm(), 1e-12 * expected.norm());
}

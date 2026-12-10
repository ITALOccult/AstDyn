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

/**
 * @file test_close_approach.cpp
 * @brief CloseApproachDetector with its default settings.
 *
 * Until this fix the default detection distance was 0.05 * constants::AU,
 * with AU in km, used as metres: 7480 km instead of 0.05 AU.
 */
#include <gtest/gtest.h>

#include <astdyn/close_approach/CloseApproach.hpp>
#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/propagation/Integrator.hpp>
#include <cstdlib>
#include <fstream>
#include <memory>

using namespace astdyn;
using close_approach::BodyType;

TEST(CloseApproach, DefaultDetectionDistanceIsTwentiethOfAnAu) {
    const close_approach::CloseApproachSettings settings;
    EXPECT_DOUBLE_EQ(settings.detection_distance, 0.05 * 1.495978707e11);
}

// A body 0.02 AU outside the Earth, moving with it, is found with the
// default settings.
TEST(CloseApproach, BodyNearTheEarthIsDetectedWithDefaults) {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    auto propagator = std::make_shared<propagation::Propagator>(
        std::make_shared<propagation::RKF78Integrator>(0.1, 1e-12), ephemeris,
        propagation::PropagatorSettings{});
    const auto t0 = time::EpochTDB::from_mjd(61000.0);
    const auto earth = ephemeris->getState(ephemeris::CelestialBody::EARTH, t0);
    const Eigen::Vector3d r = earth.position.to_eigen_si();
    const Eigen::Vector3d offset = r.normalized() * 0.02 * 1.495978707e11;
    const physics::CartesianStateTyped<core::GCRF> start(
        t0,
        math::Vector3<core::GCRF, physics::Distance>::from_si(
            r.x() + offset.x(), r.y() + offset.y(), r.z() + offset.z()),
        earth.velocity, physics::GravitationalParameter::sun());

    close_approach::CloseApproachDetector detector(propagator, ephemeris);
    const auto found =
        detector.detect(start, t0, time::EpochTDB::from_mjd(t0.mjd() + 10.0));

    bool has_earth = false;
    for (const auto& ca : found)
        has_earth = has_earth || ca.body == BodyType::EARTH;
    EXPECT_TRUE(has_earth) << found.size() << " approaches";
}

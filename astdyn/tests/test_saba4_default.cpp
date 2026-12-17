/**
 * @file test_saba4_default.cpp
 * @brief SABA4 with its default settings follows RKF78 on a main-belt orbit
 *        with the planets.
 *
 * Up to 4.2.1 the default tolerance (1e-6 on the SABA4 - SABA2 difference
 * of a step) let the step grow to about 50 days: (203) Pompeja ended 219 km
 * off after one year with the full force model.
 */

#include <gtest/gtest.h>

#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/propagation/Integrator.hpp>
#include <astdyn/propagation/OrbitalElements.hpp>
#include <astdyn/propagation/Propagator.hpp>
#include <astdyn/propagation/saba4_integrator.hpp>
#include <cstdlib>
#include <fstream>
#include <memory>

using namespace astdyn;

namespace {

propagation::PropagatorSettings planets_only() {
    propagation::PropagatorSettings settings;
    settings.include_asteroids = false;
    return settings;
}

Eigen::Vector3d position_after_one_year(
    std::shared_ptr<propagation::Integrator> integrator,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris) {
    propagation::Propagator propagator(integrator, ephemeris,
                                       planets_only());
    // (203) Pompeja, AstDyS elements at MJD 61000 TDT.
    const auto start = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(
        physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            time::EpochTDB::from_mjd(61000.0),
            {2.7385249934, 0.0610971811, 3.17207917, 347.59595987,
             59.96170858, 64.76513810}));
    return propagator
        .propagate_cartesian(start, time::EpochTDB::from_mjd(61365.25))
        .position.to_eigen_si();
}

}  // namespace

TEST(Saba4Default, FollowsRkf78OnAMainBeltOrbit) {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    const Eigen::Vector3d reference = position_after_one_year(
        std::make_shared<propagation::RKF78Integrator>(0.1, 1e-14),
        ephemeris);
    const Eigen::Vector3d saba4 = position_after_one_year(
        std::make_shared<propagation::SABA4Integrator>(), ephemeris);
    EXPECT_LT((saba4 - reference).norm(), 100.0);  // metres
}

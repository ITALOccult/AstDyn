/**
 * @file test_residual_analysis.cpp
 * @brief ResidualAnalysis::analyze_orbit gives the residuals of the fit.
 *
 * Up to 4.2.1 the report used the geometric direction of the asteroid at
 * the observation epoch, without light time: on these 90 observations of
 * (820987) 2015 BK290 it gave RMS 12.3" in RA and 3.1" in Dec instead of
 * 0.27" and 0.19", and it left num_observations unset.
 */

#include <gtest/gtest.h>

#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/orbit_determination/ResidualAnalysis.hpp>
#include <astdyn/coordinates/ReferenceFrame.hpp>
#include <astdyn/propagation/Integrator.hpp>
#include <astdyn/propagation/OrbitalElements.hpp>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <memory>

using namespace astdyn;

TEST(ResidualAnalysis, ReportsTheResidualsWithLightTime) {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const std::string data = ASTDYN_TEST_DATA_DIR;
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        data + "/mpc/ObsCodes.txt");
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    propagation::PropagatorSettings settings;
    settings.include_asteroids = false;
    auto propagator = std::make_shared<propagation::Propagator>(
        std::make_shared<propagation::RKF78Integrator>(0.1, 1e-12), ephemeris,
        settings);
    // (820987) 2015 BK290, AstDyS elements at MJD 61200 TDT.
    const auto ecliptic = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(
        physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            time::EpochTDB::from_mjd(61200.0),
            {2.68777076554469, 0.103208119159221, 11.8524777541786,
             253.159103985645, 98.1398343280325, 333.016364934386}));
    const physics::CartesianStateTyped<core::GCRF> state(
        ecliptic.epoch,
        coordinates::ReferenceFrame::transform_pos<core::ECLIPJ2000,
                                                   core::GCRF>(
            ecliptic.position, ecliptic.epoch),
        coordinates::ReferenceFrame::transform_vel<core::ECLIPJ2000,
                                                   core::GCRF>(
            ecliptic.position, ecliptic.velocity, ecliptic.epoch),
        ecliptic.gm);
    const auto observations =
        observations::RWOReader::readFile(data + "/820987.rwo");
    const auto summary = orbit_determination::ResidualAnalysis::analyze_orbit(
        state, observations, propagator);
    std::printf("[analyze_orbit] %d obs rms ra %.3f dec %.3f\n",
                summary.num_observations, summary.rms_ra, summary.rms_dec);
    EXPECT_EQ(summary.num_observations, (int)observations.size());
    EXPECT_LT(summary.rms_ra, 1.0);
    EXPECT_LT(summary.rms_dec, 1.0);
}

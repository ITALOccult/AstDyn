/**
 * @file test_gauss_iod.cpp
 * @brief GaussIOD::compute reports the observations it used.
 *
 * v3.1.1 stored the chosen indices in a result it then discarded, and
 * returned the result of compute_from_three, whose indices were never
 * initialised.
 */

#include <gtest/gtest.h>

#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/orbit_determination/GaussIOD.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <cstdlib>
#include <fstream>
#include <memory>

using namespace astdyn;

TEST(GaussIod, ReportsTheObservationsItUsed) {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    const auto all = observations::RWOReader::readFile(
        std::string(ASTDYN_TEST_DATA_DIR) + "/820987.rwo");
    ASSERT_GE(all.size(), 40u);
    const std::vector<observations::OpticalObservation> window(
        all.begin(), all.begin() + 40);

    orbit_determination::GaussIOD iod(ephemeris);
    const auto result = iod.compute(window);

    ASSERT_TRUE(result.success) << result.error_message;
    ASSERT_GE(result.obs_index_1, 0);
    EXPECT_LT(result.obs_index_1, result.obs_index_2);
    EXPECT_LT(result.obs_index_2, result.obs_index_3);
    ASSERT_LT(result.obs_index_3, static_cast<int>(window.size()));
    // The solution epoch is the middle observation's.
    EXPECT_DOUBLE_EQ(
        time::to_tdb(window[result.obs_index_2].time).mjd(),
        result.epoch.mjd());
}

TEST(GaussIod, FailureWithoutASelectionHasNoIndices) {
    const auto all = observations::RWOReader::readFile(
        std::string(ASTDYN_TEST_DATA_DIR) + "/820987.rwo");
    ASSERT_GE(all.size(), 2u);
    orbit_determination::GaussIOD iod;
    const auto result = iod.compute({all[0], all[1]});
    EXPECT_FALSE(result.success);
    EXPECT_EQ(result.obs_index_1, orbit_determination::NO_OBSERVATION_INDEX);
    EXPECT_EQ(result.iterations, 0);
}

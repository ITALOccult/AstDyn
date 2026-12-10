/**
 * @file test_astdys_orbit_fitter.cpp
 * @brief AstDysOrbitFitter on the real AstDyS files of (203) Pompeja.
 *
 * Regression: set_observations_file cut every .rwo line to 80 columns and
 * read it as an MPC line, but the .rwo columns are not the MPC ones: the
 * right ascension came from the accuracy column ("1.000E-05").
 */

#include <gtest/gtest.h>

#include <astdyn/io/AstDysOrbitFitter.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <cstdlib>
#include <string>

#include "test_data_path.hpp"

using astdyn::io::AstDysOrbitFitter;

TEST(AstDysOrbitFitter, ReadsEveryRwoObservation) {
    const std::string rwo =
        astdyn::testing::test_data_file("pompeja_203_recent100.rwo");
    if (rwo.empty()) GTEST_SKIP() << "pompeja_203_recent100.rwo not found";
    AstDysOrbitFitter fitter;
    fitter.set_verbose(true);
    ::testing::internal::CaptureStdout();
    fitter.set_observations_file(rwo);
    const std::string printed = ::testing::internal::GetCapturedStdout();
    EXPECT_NE(printed.find("Loaded 100 observations"), std::string::npos)
        << printed;
}

TEST(AstDysOrbitFitter, FitsRealRwoObservationsToSubArcsecond) {
    const char* ephemeris = std::getenv("ASTDYN_EPHEMERIS_PATH");
    const char* codes = std::getenv("ASTDYN_OBSCODES");
    if (!ephemeris || !codes)
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH or ASTDYN_OBSCODES not set";
    const std::string rwo =
        astdyn::testing::test_data_file("pompeja_203_recent100.rwo");
    const std::string eq1 = astdyn::testing::test_data_file("pompeja_203.eq1");
    if (rwo.empty() || eq1.empty()) GTEST_SKIP() << "fixtures not found";
    astdyn::observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        codes);
    AstDysOrbitFitter fitter;
    fitter.set_observations_file(rwo);
    fitter.set_elements_file(eq1);
    const auto result = fitter.fit();
    EXPECT_TRUE(result.converged);
    EXPECT_LT(result.rms_ra, 1.0);
    EXPECT_LT(result.rms_dec, 1.0);
}

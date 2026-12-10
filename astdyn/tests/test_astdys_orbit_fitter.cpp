/**
 * @file test_astdys_orbit_fitter.cpp
 * @brief AstDysOrbitFitter on the real AstDyS files of (203) Pompeja.
 *
 * Regression: set_observations_file cut every .rwo line to 80 columns and
 * read it as an MPC line, but the .rwo columns are not the MPC ones: the
 * right ascension came from the accuracy column ("1.000E-05").
 * Regression: an .eq1 file without its EQU or MJD record left the elements
 * uninitialised instead of being refused.
 */

#include <gtest/gtest.h>

#include <astdyn/io/AstDysOrbitFitter.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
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

namespace {
std::string eq1_with_lines(const std::string& name, const std::string& body) {
    const auto path = std::filesystem::temp_directory_path() / name;
    std::ofstream(path) << "format  = 'OEF2.0'\nEND_OF_HEADER\n" << body;
    return path.string();
}
}  // namespace

TEST(AstDysOrbitFitter, RefusesEq1WithoutEquinoctialRecord) {
    const auto path = eq1_with_lines("adf_no_equ.eq1",
                                     " MJD     61000.000000000 TDT\n");
    AstDysOrbitFitter fitter;
    EXPECT_THROW(fitter.set_elements_file(path), std::runtime_error);
}

TEST(AstDysOrbitFitter, RefusesEq1WithoutEpochRecord) {
    const auto path = eq1_with_lines(
        "adf_no_mjd.eq1",
        " EQU   2.7383 0.0451 0.0418 0.0099 0.0258 316.0412\n");
    AstDysOrbitFitter fitter;
    EXPECT_THROW(fitter.set_elements_file(path), std::runtime_error);
}

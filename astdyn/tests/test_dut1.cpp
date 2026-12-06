/**
 * @file test_dut1.cpp
 * @brief UT1-UTC from IERS data.
 *
 * Regression: without an IERS file the code held a built-in table whose last
 * value was "-0.150 s (approximate)" for every date after 2025-01-01, while
 * IERS gives +0.0463 s on 2025-01-01 and +0.0706 s on 2026-01-30.
 * Reference values: IERS Rapid Service finals2000A.all,
 * https://datacenter.iers.org/data/9/finals2000A.all (file of 2026-12-03).
 * tests/data/finals2000A_extract.all holds three lines of that file
 * (MJD 61398, 61399 and the last line, which has no UT1-UTC prediction).
 */

#include <gtest/gtest.h>
#include <astdyn/time/TimeScale.hpp>
#include <fstream>
#include <string>

using namespace astdyn::time;

namespace {
std::string data_file(const char* name) {
#ifdef ASTDYN_TEST_DATA_DIR
    // ctest runs from the build directory: the relative paths below miss there.
    if (const std::string path = std::string(ASTDYN_TEST_DATA_DIR) + "/" + name; std::ifstream(path).good()) return path;
#endif
    for (const char* dir : {"tests/data/", "../tests/data/", "../../tests/data/"}) {
        const std::string path = std::string(dir) + name;
        if (std::ifstream(path).good()) return path;
    }
    if (const char* d = std::getenv("ASTDYN_TEST_DATA")) return std::string(d) + "/" + name;
    return name;
}
}  // namespace

TEST(Dut1Test, BuiltInTableHasIersValues) {
    ASSERT_TRUE(load_dut1_data(""));
    EXPECT_NEAR(get_dut1(60676.0), 0.0462673, 1e-7);   // 2025-01-01, was -0.150
    EXPECT_NEAR(get_dut1(60310.0), 0.0087837, 1e-7);   // 2024-01-01, was -0.094
}

TEST(Dut1Test, ReadsIersFinalsFile) {
    ASSERT_TRUE(load_dut1_data(data_file("finals2000A_extract.all")));
    EXPECT_NEAR(get_dut1(61398.0), -0.1138604, 1e-7);
    EXPECT_NEAR(get_dut1(61399.0), -0.1146203, 1e-7);
    EXPECT_NEAR(get_dut1(61398.5), 0.5 * (-0.1138604 - 0.1146203), 1e-7);
    EXPECT_NE(dut1_source().find("finals2000A_extract.all"), std::string::npos);
    load_dut1_data("");  // leave the default for the other tests
}

TEST(Dut1Test, LinesWithoutUt1AreIgnored) {
    // The last line of finals2000A.all has no UT1-UTC: it used to be read as
    // "MJD = year, UT1-UTC = month" by the two-column fallback.
    ASSERT_TRUE(load_dut1_data(data_file("finals2000A_extract.all")));
    EXPECT_NEAR(get_dut1(61500.0), -0.1146203, 1e-7);  // held at the last real value
    load_dut1_data("");
}

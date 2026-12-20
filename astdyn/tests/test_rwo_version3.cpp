/**
 * @file test_rwo_version3.cpp
 * @brief The .rwo of OrbFit 5 (version 3, ESA NEOCC) reads like version 2.
 */
#include <gtest/gtest.h>

#include <astdyn/observations/RWOReader.hpp>

using namespace astdyn::observations;

TEST(RwoVersion3, WideDesignationIsRead) {
    const auto observations = RWOReader::readFile(
        std::string(ASTDYN_TEST_DATA_DIR) + "/neocc/1620_excerpt.rwo");
    ASSERT_EQ(observations.size(), 23u);
    const auto& first = observations.front();
    EXPECT_EQ(first.object_designation, "1620");
    EXPECT_EQ(first.observatory_code, "675");
    // 1951 08 31.45556, RA 02 06 07.380, Dec +25 24 45.50
    EXPECT_NEAR(first.time.mjd(), 33889.45556, 1e-5);
    EXPECT_NEAR(first.ra.to_deg(), (2 + 6 / 60.0 + 7.38 / 3600.0) * 15.0,
                1e-6);
    EXPECT_NEAR(first.dec.to_deg(), 25 + 24 / 60.0 + 45.5 / 3600.0, 1e-6);
    EXPECT_NEAR(first.sigma_ra.to_arcsec(), 2.5, 1e-9);
}

/**
 * @file test_occult4_astrometry.cpp
 * @brief Occultations of (116) Sirona read as astrometry.
 */
#include <gtest/gtest.h>

#include <astdyn/observations/Occult4Astrometry.hpp>
#include <astdyn/time/TimeScale.hpp>

#include <cmath>

using namespace astdyn;
using namespace astdyn::observations;

namespace {

const std::string SIRONA =
    std::string(ASTDYN_TEST_DATA_DIR) + "/occult4/116_events.xml";

}  // namespace

TEST(Occult4Astrometry, StarPlusOffsetsAtTheReferenceTime) {
    const auto all = read_occult4_astrometry(SIRONA, {"116"});
    ASSERT_EQ(all.size(), 3u);
    const auto& first = all.front();
    EXPECT_EQ(first.observatory_code, OCCULTATION_STATION);
    // 2005 11 11, 5.0651930 h UTC
    EXPECT_NEAR(first.time.mjd(),
                time::calendar_to_mjd(2005, 11, 11) + 5.0651930 / 24.0, 1e-9);
    // Star 1.7809842058 h, 8.268957672 deg; offsets -0.0439" and 1.8782".
    const double dec_deg = 8.268957672 + 1.8782 / 3600.0;
    EXPECT_NEAR(first.dec.to_deg(), dec_deg, 1e-10);
    const double ra_deg =
        1.7809842058 * 15.0 -
        0.0439 / 3600.0 / std::cos(8.268957672 * M_PI / 180.0);
    EXPECT_NEAR(first.ra.to_deg(), ra_deg, 1e-10);
    // 1.5 mas of the fit and 2.16 mas of the star, in quadrature.
    EXPECT_NEAR(first.sigma_ra.to_arcsec() * 1000.0, std::hypot(1.5, 2.16),
                1e-9);
    ASSERT_TRUE(first.radec_covariance_arcsec2.has_value());
}

TEST(Occult4Astrometry, OnlyEarlierEventsOfTheAsteroid) {
    const double before = time::calendar_to_mjd(2010, 1, 1);
    EXPECT_EQ(read_occult4_astrometry(SIRONA, {"116", before}).size(), 2u);
    EXPECT_TRUE(read_occult4_astrometry(SIRONA, {"117"}).empty());
}

/**
 * @file test_horizons_client.cpp
 * @brief Epoch formatting sent to JPL Horizons.
 *
 * Regression: the Julian date was written with six decimals (86 ms). For an
 * epoch at integer MJD TDB converted to UTC (fraction 0.000800741 d) the
 * instant asked to Horizons moved by ~22 ms, ~0.4 mas along track.
 */

#include <gtest/gtest.h>
#include <astdyn/io/HorizonsClient.hpp>
#include <string>

using astdyn::io::HorizonsClient;

TEST(HorizonsClientTest, JulianDateKeepsNineDecimals) {
    EXPECT_EQ(HorizonsClient::format_julian_date(2461200.500800741), "JD2461200.500800741");
}

TEST(HorizonsClientTest, JulianDateRoundTripsBelowAMillisecond) {
    const double jd = 2461020.500800733;
    const double parsed = std::stod(HorizonsClient::format_julian_date(jd).substr(2));
    constexpr double SECONDS_PER_DAY = 86400.0;
    EXPECT_LT(std::abs(parsed - jd) * SECONDS_PER_DAY, 1.0e-3);
}

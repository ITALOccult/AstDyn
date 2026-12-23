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

namespace {

Occult4Selection sirona_with_path_sigmas() {
    Occult4Selection selection{"116"};
    selection.sigmas = OccultationSigmas::PATH;
    return selection;
}

}  // namespace

// 2013 08 20: one chord pair, 2.3 mas along and 18.8 across at PA 352.814,
// star 0.04 and 0.02 mas.
TEST(Occult4Astrometry, PathEllipseBecomesACorrelatedCovariance) {
    const auto all =
        read_occult4_astrometry(SIRONA, sirona_with_path_sigmas());
    ASSERT_EQ(all.size(), 3u);
    const Eigen::Matrix2d cov_mas2 =
        *all.back().radec_covariance_arcsec2 * 1.0e6;
    const double angle = 352.814 * M_PI / 180.0;
    const Eigen::Vector2d across(std::sin(angle), std::cos(angle));
    const Eigen::Vector2d along(std::cos(angle), -std::sin(angle));
    EXPECT_NEAR(std::sqrt(across.dot(cov_mas2 * across)), 18.8, 1e-3);
    EXPECT_NEAR(std::sqrt(along.dot(cov_mas2 * along)), 2.3, 1e-3);
    EXPECT_NEAR(across.dot(cov_mas2 * along), 0.0, 1e-2);
    EXPECT_NEAR(all.back().sigma_ra.to_arcsec() * 1000.0,
                std::sqrt(cov_mas2(0, 0)), 1e-9);
}

// 2005 11 11: 2.0 mas both ways, star 2.16 and 1.73 mas in quadrature.
TEST(Occult4Astrometry, PathSigmasIncludeTheStar) {
    const auto first =
        read_occult4_astrometry(SIRONA, sirona_with_path_sigmas()).front();
    EXPECT_NEAR(first.sigma_ra.to_arcsec() * 1000.0, std::hypot(2.0, 2.16),
                1e-6);
    EXPECT_NEAR(first.sigma_dec.to_arcsec() * 1000.0, std::hypot(2.0, 1.73),
                1e-6);
}

TEST(Occult4Astrometry, PathSigmasLeaveThePositionAlone) {
    const auto radec = read_occult4_astrometry(SIRONA, {"116"});
    const auto path =
        read_occult4_astrometry(SIRONA, sirona_with_path_sigmas());
    ASSERT_EQ(radec.size(), path.size());
    for (std::size_t i = 0; i < radec.size(); ++i) {
        EXPECT_EQ(radec[i].ra.to_deg(), path[i].ra.to_deg());
        EXPECT_EQ(radec[i].dec.to_deg(), path[i].dec.to_deg());
    }
}

TEST(Occult4Astrometry, CatalogRecordsOfTheSameEventsAreDropped) {
    const auto occultations = read_occult4_astrometry(SIRONA, {"116"});
    auto same_event = occultations.front();
    same_event.observatory_code = TOPOCENTRIC_OCCULTATION_STATION;
    auto other_station = same_event;
    other_station.observatory_code = "703";
    auto other_event = same_event;
    other_event.time =
        time::EpochUTC::from_mjd(same_event.time.mjd() + 1.0);
    std::vector<OpticalObservation> all{same_event, other_station,
                                        other_event};
    EXPECT_EQ(drop_catalog_occultations(occultations, all), 1u);
    ASSERT_EQ(all.size(), 2u);
    EXPECT_EQ(all.front().observatory_code, "703");
}

TEST(Occult4Astrometry, SigmaNames) {
    EXPECT_EQ(occultation_sigmas_named("radec"), OccultationSigmas::RADEC);
    EXPECT_EQ(occultation_sigmas_named("path"), OccultationSigmas::PATH);
    EXPECT_THROW(static_cast<void>(occultation_sigmas_named("ellipse")),
                 std::invalid_argument);
}

/**
 * @file test_shadow_track.cpp
 * @brief Offsets across the track against an independent computation.
 *
 * Event: (4337) Arecibo, 2027-04-01, elements written by ioccultcalc 4.4.1.
 * The expected places come from a separate Python program that uses astropy's
 * sidereal time and works on the equator of date, with no code of AstDyn.
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/ShadowTrack.hpp>
#include <astdyn/time/TimeScale.hpp>

using namespace astdyn;
using namespace astdyn::astrometry::shadow_track;
using astrometry::Angle;

namespace {

constexpr double REFERENCE_UT_H = 12.085311736912;

ShadowTrack arecibo_track() {
    BesselianMotion motion;
    motion.position = {.037258807964, .796630243234};
    motion.rate = {7.746523855191, -.361547351102};
    motion.second = {-.005777385668, -.000189205646};
    motion.third = {1.258011e-07, 3.127566e-08};
    return ShadowTrack({time::EpochUTC::from_mjd(
                            time::calendar_to_mjd(2027, 4, 1, REFERENCE_UT_H / 24.0)),
                        motion, Angle::from_deg(18.341906961 * 15.0),
                        Angle::from_deg(-24.708277970)});
}

Site site_at(double latitude_deg, double longitude_deg) {
    return {Angle::from_deg(latitude_deg), Angle::from_deg(longitude_deg), 0.0};
}

struct ExpectedPass {
    double latitude_deg, longitude_deg, cross_track_km, ut_h, star_altitude_deg;
};

}  // namespace

TEST(ShadowTrack, SitePassMatchesTheIndependentProgram) {
    const ShadowTrack track = arecibo_track();
    for (const ExpectedPass& expected :
         {ExpectedPass{32.7157, -117.1611, 8.1923, 12.0396484, 28.8436},
          ExpectedPass{32.5839, -117.1131, 0.8479, 12.0396817, 28.9809},
          ExpectedPass{32.5149, -117.0382, -2.0494, 12.0397884, 29.0696},
          ExpectedPass{30.3746, -109.6885, -13.5046, 12.0528003, 33.2145}}) {
        const auto pass = track.site_pass(site_at(expected.latitude_deg, expected.longitude_deg));
        EXPECT_NEAR(pass.cross_track_km, expected.cross_track_km, 0.05);
        EXPECT_NEAR((REFERENCE_UT_H + pass.hours) * 3600.0, expected.ut_h * 3600.0, 0.1);
        EXPECT_NEAR(pass.star_altitude_deg, expected.star_altitude_deg, 0.01);
    }
}

TEST(ShadowTrack, GroundPointMatchesTheIndependentProgram) {
    const ShadowTrack track = arecibo_track();
    const auto centre = track.ground_point({0.0, 0.0}, -0.04);
    const auto south = track.ground_point({-7.6, 0.0}, -0.04);
    ASSERT_TRUE(centre && south);
    EXPECT_NEAR(centre->latitude.to_deg(), 31.620356, 0.0005);
    EXPECT_NEAR(centre->longitude.to_deg(), -113.831581, 0.0010);
    EXPECT_NEAR(south->latitude.to_deg(), 31.495145, 0.0005);
    EXPECT_NEAR(south->longitude.to_deg(), -113.809701, 0.0010);
}

TEST(ShadowTrack, CrossingAndPassAreInverse) {
    const ShadowTrack track = arecibo_track();
    for (const double offset_km : {-20.0, -7.5, 0.0, 12.0}) {
        for (const double height_m : {0.0, 1500.0}) {
            const auto crossing = track.crossing({offset_km, height_m}, Angle::from_deg(-110.0));
            ASSERT_TRUE(crossing);
            EXPECT_NEAR(crossing->site.longitude.to_deg(), -110.0, 1e-6);
            const auto pass = track.site_pass(crossing->site);
            // The line is parallel to the shadow's motion, the pass to its
            // motion over the turning ground: 2 degrees, a thousandth.
            EXPECT_NEAR(pass.cross_track_km, offset_km, 0.03);
        }
    }
}

TEST(ShadowTrack, NoCrossingWhereTheShadowDoesNotFall) {
    EXPECT_FALSE(arecibo_track().crossing({0.0, 0.0}, Angle::from_deg(12.0)));
}

/// With the star 33 degrees high, 1000 m of height shift the shadow by 1.5 km
/// on the ground, and part of it is across the track: too much to ignore.
TEST(ShadowTrack, HeightMovesTheChord) {
    const ShadowTrack track = arecibo_track();
    Site site = site_at(30.3746, -109.6885);
    const double low_km = track.site_pass(site).cross_track_km;
    site.height_m = 1000.0;
    EXPECT_GT(std::abs(track.site_pass(site).cross_track_km - low_km), 0.3);
}

/**
 * @file test_occultation_filters.cpp
 * @brief Occultation filters and star switches.
 *
 * Regressions (measured on the (9091) Ishidatakaki event of 2026-12-25 through
 * the app bridge, 2026-12-05):
 *  - a minimum duration of 0.2 s removed the 0.33 s event: on the bridge path
 *    the library does not know the diameter, the duration was still 0 and the
 *    filter rejected every event;
 *  - the "proper motion" and "parallax" switches had no effect (impact 1565.7 km
 *    with either off).
 * The star is the one of that event, Gaia DR3 3363101199707149440 (local
 * gaia_dr3_occult_pro.db).
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/OccultationFilters.hpp>
#include <astdyn/core/Constants.hpp>
#include <cmath>

using namespace astdyn;
using namespace astdyn::astrometry;

namespace {
catalog::Star event_star() {
    catalog::Star star;
    star.source_id = 3363101199707149440LL;
    star.ra = RightAscension::from_deg(108.7903491238);
    star.dec = Declination::from_deg(18.6867452928);
    star.pm_ra_cosdec = ProperMotion::from_mas_yr(-3.5531403252874467);
    star.pm_dec = ProperMotion::from_mas_yr(-7.4047263610826448);
    star.parallax = Parallax::from_mas(2.5863465020192944);
    return star;
}

double separation_mas(const SkyCoord<core::GCRF>& a, const SkyCoord<core::GCRF>& b) {
    const double ca = std::cos(a.dec().to_rad()), cb = std::cos(b.dec().to_rad());
    const Eigen::Vector3d u(ca * std::cos(a.ra().to_rad()), ca * std::sin(a.ra().to_rad()), std::sin(a.dec().to_rad()));
    const Eigen::Vector3d v(cb * std::cos(b.ra().to_rad()), cb * std::sin(b.ra().to_rad()), std::sin(b.dec().to_rad()));
    return std::atan2(u.cross(v).norm(), u.dot(v)) * 180.0 / M_PI * 3.6e6;
}

const time::EpochTDB EVENT_EPOCH = time::EpochTDB::from_mjd(61399.0072);  // 2026-12-25
}  // namespace

TEST(OccultationFiltersTest, UnknownDurationIsNotRejected) {
    OccultationConfig config;
    config.min_duration_s = 0.2;
    OccultationParameters params{};
    params.max_duration = time::TimeDuration::from_seconds(0.0);
    EXPECT_FALSE(is_shorter_than_minimum(params, config));
}

TEST(OccultationFiltersTest, DurationAboveMinimumIsKept) {
    OccultationConfig config;
    config.min_duration_s = 0.2;
    OccultationParameters params{};
    params.max_duration = time::TimeDuration::from_seconds(0.33);
    EXPECT_FALSE(is_shorter_than_minimum(params, config));
    params.max_duration = time::TimeDuration::from_seconds(0.15);
    EXPECT_TRUE(is_shorter_than_minimum(params, config));
}

TEST(OccultationFiltersTest, ProperMotionSwitchMovesTheStar) {
    OccultationConfig with_pm, without_pm;
    without_pm.use_proper_motion = false;
    const auto star = event_star();
    const auto moved = star_position_for_config(star, EVENT_EPOCH, std::nullopt, with_pm);
    const auto fixed = star_position_for_config(star, EVENT_EPOCH, std::nullopt, without_pm);
    // 8.2 mas/yr over ~10.98 yr: ~90 mas between the two
    EXPECT_NEAR(separation_mas(moved, fixed), 8.2161 * 10.98, 1.0);
    // without proper motion the star stays at its Gaia DR3 place
    EXPECT_NEAR(fixed.ra().to_deg(), 108.7903491238, 1e-9);
    EXPECT_NEAR(fixed.dec().to_deg(), 18.6867452928, 1e-9);
}

TEST(OccultationFiltersTest, ParallaxSwitchIgnoresTheObserver) {
    OccultationConfig with_plx, without_plx;
    without_plx.use_parallax = false;
    const auto star = event_star();
    const Eigen::Vector3d earth_m(constants::AU * 1000.0, 0.0, 0.0);
    const auto seen_from_earth = star_position_for_config(star, EVENT_EPOCH, earth_m, with_plx);
    const auto barycentric = star_position_for_config(star, EVENT_EPOCH, std::nullopt, with_plx);
    const auto switched_off = star_position_for_config(star, EVENT_EPOCH, earth_m, without_plx);
    EXPECT_GT(separation_mas(seen_from_earth, barycentric), 0.5);   // parallax 2.59 mas, partly projected
    EXPECT_LT(separation_mas(switched_off, barycentric), 1e-6);
}

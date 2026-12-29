// Path visibility on two real events of (4337) Arecibo found by ioccultcalc
// (search of 2026-12-06): the Besselian elements below are copied from its JSON.
// 2026-12-09 06:24 UT crosses Africa to Australia in daylight; 2027-04-01
// 12:05 UT crosses the south-western USA before dawn.
#include <gtest/gtest.h>

#include "astdyn/astrometry/OccultationMapper.hpp"
#include "astdyn/time/TimeScale.hpp"

#include "../src/astrometry/OccultationRejections.hpp"

using namespace astdyn;
using namespace astdyn::astrometry;

namespace {

constexpr double EARTH_RADIUS_M = 6378137.0;
constexpr double SECONDS_PER_HOUR = 3600.0;

struct BesselianElements {
    double x, y, dx, dy, d2x, d2y, d3x, d3y;  // Earth radii and hours
    double tca_mjd_utc, star_ra_h, star_dec_deg;
};

OccultationParameters parameters_of(const BesselianElements& e) {
    const double per_s = EARTH_RADIUS_M / SECONDS_PER_HOUR;
    const double per_s2 = per_s / SECONDS_PER_HOUR, per_s3 = per_s2 / SECONDS_PER_HOUR;
    OccultationParameters p{};
    p.xi_ca = physics::Distance::from_m(e.x * EARTH_RADIUS_M);
    p.eta_ca = physics::Distance::from_m(e.y * EARTH_RADIUS_M);
    p.dxi_dt = physics::Velocity::from_ms(e.dx * per_s);
    p.deta_dt = physics::Velocity::from_ms(e.dy * per_s);
    p.d2xi_dt2 = 2.0 * e.d2x * per_s2;
    p.d2eta_dt2 = 2.0 * e.d2y * per_s2;
    p.d3xi_dt3 = 6.0 * e.d3x * per_s3;
    p.d3eta_dt3 = 6.0 * e.d3y * per_s3;
    p.t_ca = time::to_tdb(time::EpochUTC::from_mjd(e.tca_mjd_utc));
    return p;
}

PathVisibility visibility_of(const BesselianElements& e) {
    return OccultationMapper::assess_visibility(
        parameters_of(e), {RightAscension::from_deg(e.star_ra_h * 15.0), Declination::from_deg(e.star_dec_deg)},
        nullptr);
}

// MJD 61383 = 2026-12-09; 61496 = 2027-04-01.
const BesselianElements DAYLIGHT_2026_12_09{
    0.04359025894515963, 0.1333744042567785, 25.54705463983872, -6.230021690969386,
    -0.001891819300308697, 0.0004003237367139904, -1.5308233125068017e-06, 3.485490150528275e-07,
    61383.0 + 6.401416316628456 / 24.0, 15.740294185794122, -20.117426222154975};
const BesselianElements NIGHT_2027_04_01{
    0.03801954760071668, 0.7965562672188321, 7.746522793821674, -0.36154739402251285,
    -0.005777387002234133, -0.0001892055591054905, 1.1313719210070463e-07, 3.186517031484025e-08,
    61496.0 + 12.085488315671682 / 24.0, 18.341906909479516, -24.708277993190592};

} // namespace

TEST(PathVisibility, PreDawnPathOverTheUsaIsObservable) {
    const auto v = visibility_of(NIGHT_2027_04_01);
    EXPECT_TRUE(v.is_observable);
    EXPECT_LT(v.darkest_sun_altitude_deg, -25.0);
    EXPECT_GE(v.star_altitude_deg, 10.0);
}

TEST(PathVisibility, DaylightPathIsNotObservable) {
    const auto v = visibility_of(DAYLIGHT_2026_12_09);
    EXPECT_FALSE(v.is_observable);
    EXPECT_GT(v.darkest_sun_altitude_deg, -12.0);
}

// The search filter on an event with the Sun next to the star: daylight along
// the whole track. Only the limit on the Sun is removed, not the others.
TEST(SunLimit, DaylightEventIsKeptOnlyWithoutTheLimit) {
    auto p = parameters_of(DAYLIGHT_2026_12_09);
    p.substar_lat = p.subsolar_lat = Angle::from_deg(-20.0);
    p.substar_lon = p.subsolar_lon = Angle::from_deg(80.0);
    p.moon_dist = Angle::from_deg(90.0);
    OccultationConfig config;
    EXPECT_TRUE(occultation::is_rejected(p, catalog::Star{}, config));
    config.min_sun_altitude = NO_SUN_LIMIT_DEG;
    EXPECT_FALSE(occultation::is_rejected(p, catalog::Star{}, config));
    config.min_object_altitude = 90.0;
    EXPECT_TRUE(occultation::is_rejected(p, catalog::Star{}, config));
}

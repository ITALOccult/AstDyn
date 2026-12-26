/**
 * @file test_chebyshev_ra_seam.cpp
 * @brief Daily Chebyshev fits of a body crossing RA 0h.
 *
 * Regression: the RA samples were fitted as read, in [0, 360): on the day
 * (9091) crosses 0h (2026-02-15) the series jumped from 359.9 to 0.0 deg
 * and the fit returned RA 332.7 deg six hours after midnight, 396 deg at
 * noon. Stars near the path that day were never found.
 */
#include <astdyn/catalog/CatalogIntegration.hpp>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/pipeline/Pipeline.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <cstdlib>

#include "test_data_path.hpp"

namespace {

using namespace astdyn;

double wrapped_difference_deg(double a_deg, double b_deg) {
    return std::remainder(a_deg - b_deg, 360.0);
}

/// The session turns the process-wide offline mode on and needs an IERS file:
/// later tests in the same process must find the mode and the tables as before.
class OfflineModeRestorer {
public:
    OfflineModeRestorer() : was_offline_(io::is_offline_mode()) {}
    ~OfflineModeRestorer() {
        io::set_offline_mode(astdyn::core::Switch{was_offline_});
        time::load_dut1_data("");
    }

private:
    bool was_offline_;
};

}  // namespace

TEST(ChebyshevRaSeam, DayCrossingZeroHoursFitsContinuousRa) {
    const char* ephemeris = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!ephemeris) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const OfflineModeRestorer restore_offline_mode;
    pipeline::SessionOptions options;
    options.planetary_ephemeris_file = ephemeris;
    options.is_offline = true;
    // Off line the session refuses to run without an IERS file.
    ASSERT_TRUE(time::load_dut1_data(
        astdyn::testing::test_data_file("finals2000A_extract.all")));
    pipeline::Session session(options);
    const auto orbit =
        pipeline::load_orbit_eq1(astdyn::testing::test_data_file("9091.eq1"));

    const double day_jd = 2461072.5;  // 2026-02-15, RA passes 0h
    const auto day = catalog::fit_chebyshev(
        orbit.elements, {time::EpochTDB::from_jd(day_jd + 0.5), 1.0},
        session.config());
    for (double hour_fraction : {0.0, 0.25, 0.37, 0.5, 0.75, 1.0}) {
        const double jd = day_jd + hour_fraction;
        // A short window around jd does not cross 0h: the reference.
        const auto local = catalog::fit_chebyshev(
            orbit.elements, {time::EpochTDB::from_jd(jd), 0.02},
            session.config());
        const double ra_day = std::get<0>(day.evaluate_all(jd));
        const double ra_local = std::get<0>(local.evaluate_all(jd));
        EXPECT_LT(std::abs(wrapped_difference_deg(ra_day, ra_local)), 1e-6)
            << "at JD " << jd;
    }
}

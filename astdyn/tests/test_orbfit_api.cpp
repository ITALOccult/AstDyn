/**
 * @file test_orbfit_api.cpp
 * @brief OrbFitAPI::prepare_initial_state turns ecliptic elements into GCRF.
 *
 * Regression: the GCRF state was built from a dangling Eigen expression and
 * with GM in AU^3/day^2 where m^3/s^2 was expected, so the elements came out
 * as a ~1e-15 AU, e = 1 (or NaN). A rotation of the frame keeps a and e.
 */

#include <gtest/gtest.h>
#include <astdyn/orbit_determination/OrbFitAPI.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>

using astdyn::orbit_determination::OrbFitAPI;

namespace {
std::string write_eq1() {
    const auto path =
        std::filesystem::temp_directory_path() / "orbfit_api_9091.eq1";
    std::ofstream out(path);
    out << "format  = 'OEF2.0'\nEND_OF_HEADER\n"
           " EQU   2.4422006007606352E+00  -0.127068240804894   "
           "0.160903058776970   -0.000117172683929   -0.021044979438539  "
           "34.3772845966664\n"
           " MJD     61200.000000000 TDT\n";
    return path.string();
}
}  // namespace

TEST(OrbFitApi, InitialStateInGcrfKeepsSizeAndShape) {
    const auto equ = OrbFitAPI::parse_eq1(write_eq1());
    const auto ecliptic = astdyn::propagation::equinoctial_to_keplerian(equ);
    const auto gcrf = OrbFitAPI::prepare_initial_state(equ);
    EXPECT_NEAR(gcrf.a(), ecliptic.semi_major_axis, 1e-9);
    EXPECT_NEAR(gcrf.e(), ecliptic.eccentricity, 1e-9);
    // Low ecliptic inclination becomes ~ the obliquity in the equator frame.
    EXPECT_GT(std::abs(gcrf.i() - ecliptic.inclination), 0.1);
    for (double value : gcrf.raw_values()) EXPECT_TRUE(std::isfinite(value));
}

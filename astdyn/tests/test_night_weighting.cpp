/**
 * @file test_night_weighting.cpp
 * @brief Night models of the fit: AstDyS night factor in the .rwo sigmas,
 *        JPL / AstDyS / correlated factors, measured night correlations.
 */

#include <gtest/gtest.h>

#include <astdyn/core/Constants.hpp>
#include <astdyn/observations/AstDysNightSigmas.hpp>
#include <astdyn/observations/NightWeighting.hpp>
#include <astdyn/observations/NightWeightingConstants.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <astdyn/observations/ObservingNight.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/observations/StationWeightTable.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>

using namespace astdyn;
using namespace astdyn::observations;

namespace {

OpticalObservation observation_at(const std::string& station, double mjd_utc,
                                  double sigma_arcsec) {
    OpticalObservation obs;
    obs.observatory_code = station;
    obs.time = time::EpochUTC::from_mjd(mjd_utc);
    obs.sigma_ra = astrometry::Angle::from_arcsec(sigma_arcsec);
    obs.sigma_dec = astrometry::Angle::from_arcsec(sigma_arcsec);
    return obs;
}

/// @p count observations of a station unknown to the database, one hour
/// apart within one UTC day, sigma 0.5".
std::vector<OpticalObservation> one_night(int count) {
    std::vector<OpticalObservation> night;
    for (int i = 0; i < count; ++i)
        night.push_back(observation_at("Z98", 61000.1 + i / 24.0, 0.5));
    return night;
}

double sigma_ra_arcsec(const std::vector<OpticalObservation>& obs) {
    return obs.front().sigma_ra.to_arcsec();
}

}  // namespace

TEST(AstDysNightSigmas, RwoSigmasGoBackToTheStationValue) {
    auto obs = RWOReader::readFile(std::string(ASTDYN_TEST_DATA_DIR) +
                                   "/pompeja_203.rwo");
    ASSERT_FALSE(obs.empty());
    EXPECT_GT(remove_astdys_night_factor(obs), 0);
    int checked = 0;
    for (const auto& o : obs) {
        const bool is_t05_2025 = o.observatory_code == "T05" &&
                                 o.time.mjd() > 60676.0 &&
                                 o.time.mjd() < 60800.0;
        if (!is_t05_2025) continue;
        // .rwo: 1.039" with 3 observations a night, 1.200" with 4.
        EXPECT_NEAR(o.sigma_ra.to_arcsec(), 0.6, 1.0e-3);
        EXPECT_NEAR(o.sigma_dec.to_arcsec(), 0.6, 1.0e-3);
        ++checked;
    }
    EXPECT_GT(checked, 10);
}

TEST(AstDysNightSigmas, ObservationsNotFromTheRwoAreLeftAlone) {
    auto obs = one_night(9);
    EXPECT_EQ(remove_astdys_night_factor(obs), 0);
    EXPECT_DOUBLE_EQ(sigma_ra_arcsec(obs), 0.5);
}

TEST(NightWeighting, JplInflatesOnlyBeyondFourANight) {
    auto four = one_night(4);
    EXPECT_EQ(apply_night_weighting(four, {NightWeightingModel::JPL}), 0);
    auto eight = one_night(8);
    EXPECT_EQ(apply_night_weighting(eight, {NightWeightingModel::JPL}), 8);
    EXPECT_NEAR(sigma_ra_arcsec(eight), 0.5 * std::sqrt(2.0), 1e-12);
}

TEST(NightWeighting, AstDysMakesEveryNightWorthOneObservation) {
    auto three = one_night(3);
    apply_night_weighting(three, {NightWeightingModel::ASTDYS});
    EXPECT_NEAR(sigma_ra_arcsec(three), 0.5 * std::sqrt(3.0), 1e-12);
}

TEST(NightWeighting, CorrelatedUsesTheDefaultWithoutTable) {
    auto five = one_night(5);
    apply_night_weighting(five, {NightWeightingModel::CORRELATED});
    const double rho = night_weighting::DEFAULT_CORRELATION;
    EXPECT_NEAR(sigma_ra_arcsec(five), 0.5 * std::sqrt(1.0 + 4.0 * rho), 1e-12);
}

TEST(NightWeighting, CorrelatedUsesTheStationsMeasuredCorrelation) {
    StationWeightTable table;
    // 30 nights of residuals (0.3", 0.1"): covariance 0.03, variance 0.05.
    for (int night = 0; night < 30; ++night)
        table.add_night("Z98", 2025, {{0.3, 0.3}, {0.1, 0.1}});
    const auto rho = table.correlations("Z98", 2025);
    ASSERT_TRUE(rho.has_value());
    EXPECT_NEAR(rho->ra, 0.6, 1e-12);
    auto five = one_night(5);
    apply_night_weighting(five, {NightWeightingModel::CORRELATED, &table});
    EXPECT_NEAR(sigma_ra_arcsec(five), 0.5 * std::sqrt(1.0 + 4.0 * 0.6), 1e-12);
}

TEST(NightWeighting, VeresOnInputKeepsTheOldRule) {
    auto eight = one_night(8);
    apply_night_weighting(eight, {});
    EXPECT_NEAR(sigma_ra_arcsec(eight), 0.5 * std::sqrt(2.0), 1e-12);
}

TEST(NightWeighting, NoSigmaGoesBelowTheStationsScatter) {
    StationWeightTable scatter;
    for (int k = 0; k < 30; ++k) {
        const double sign = (k % 2 == 0) ? 1.0 : -1.0;
        scatter.add_residual("Z98", 2025, 1.2 * sign, -0.3 * sign);
    }
    auto four = one_night(4);
    NightWeighting weighting{NightWeightingModel::JPL};
    weighting.floors = &scatter;
    EXPECT_EQ(apply_night_weighting(four, weighting), 4);
    EXPECT_NEAR(sigma_ra_arcsec(four), 1.2, 1e-12);
    EXPECT_NEAR(four.front().sigma_dec.to_arcsec(), 0.5, 1e-12);
}

TEST(NightWeighting, ModelsAreNamedInTheConfiguration) {
    EXPECT_EQ(night_weighting_model_named("jpl"), NightWeightingModel::JPL);
    EXPECT_EQ(night_weighting_model_named("correlated"),
              NightWeightingModel::CORRELATED);
    EXPECT_THROW(night_weighting_model_named("nessuno"), std::invalid_argument);
}

TEST(ObservingNight, ALocalNightCrossesUtcMidnight) {
    Observatory europe;
    europe.code = "Z97";
    europe.longitude = 15.0 * constants::DEG_TO_RAD;
    ObservatoryDatabase::getInstance().addObservatory(europe);
    const ObservingTime evening{"Z97", 61000.0 - 2.0 / 24.0};
    const ObservingTime morning{"Z97", 61000.0 + 2.0 / 24.0};
    EXPECT_EQ(night_of(evening, NightClock::LOCAL_NIGHT),
              night_of(morning, NightClock::LOCAL_NIGHT));
    EXPECT_NE(night_of(evening, NightClock::UTC_DAY),
              night_of(morning, NightClock::UTC_DAY));
}

TEST(StationWeightTable, NegativeCorrelationsCountAsNone) {
    StationWeightTable table;
    for (int night = 0; night < 30; ++night)
        table.add_night("Z98", 2025, {{0.3, 0.3}, {-0.3, -0.3}});
    const auto rho = table.correlations("Z98", 2025);
    ASSERT_TRUE(rho.has_value());
    EXPECT_DOUBLE_EQ(rho->ra, 0.0);
    EXPECT_FALSE(StationWeightTable().correlations("Z98", 2025));
}

TEST(StationWeightTable, FileKeepsTheNightPairsAndReadsOldTables) {
    StationWeightTable table;
    for (int night = 0; night < 30; ++night)
        table.add_night("Z98", 2025, {{0.3, 0.3}, {0.1, 0.1}});
    const auto path = std::filesystem::temp_directory_path() / "nights.tab";
    ASSERT_TRUE(table.write(path.string()));
    const auto again = StationWeightTable::read(path.string());
    ASSERT_TRUE(again.correlations("Z98", 2025).has_value());
    EXPECT_NEAR(again.correlations("Z98", 2025)->ra, 0.6, 1e-6);
    {
        std::ofstream old(path);
        old << "astdyn-station-weights 1\ncell F51 2025 40 3.6 3.6\n";
    }
    const auto old_table = StationWeightTable::read(path.string());
    EXPECT_TRUE(old_table.sigmas("F51", 2025).has_value());
    EXPECT_FALSE(old_table.correlations("F51", 2025).has_value());
    std::filesystem::remove(path);
}

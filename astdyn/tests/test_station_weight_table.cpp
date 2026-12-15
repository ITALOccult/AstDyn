/**
 * @file test_station_weight_table.cpp
 * @brief Station weight table: sums, fallback to all years, file and update.
 */

#include <gtest/gtest.h>

#include <astdyn/observations/StationWeightTable.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>

using namespace astdyn;
using observations::StationWeightTable;

namespace {

/// Residuals of 0.3" in RA and 0.4" in Dec, enough to make a cell count.
void add_residuals(StationWeightTable& table, const std::string& station,
                   int year, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i)
        table.add_residual(station, year, (i % 2 ? 0.3 : -0.3),
                           (i % 2 ? -0.4 : 0.4));
}

std::filesystem::path temporary(const std::string& name) {
    return std::filesystem::temp_directory_path() / name;
}

}  // namespace

TEST(StationWeightTable, SigmasAreTheRmsOfTheResiduals) {
    StationWeightTable table;
    add_residuals(table, "F51", 2025, observations::STATION_TABLE_MIN_RESIDUALS);
    const auto sigmas = table.sigmas("F51", 2025);
    ASSERT_TRUE(sigmas.has_value());
    EXPECT_NEAR(sigmas->ra_arcsec, 0.3, 1e-12);
    EXPECT_NEAR(sigmas->dec_arcsec, 0.4, 1e-12);
}

TEST(StationWeightTable, AYearWithFewResidualsBorrowsAllYears) {
    StationWeightTable table;
    add_residuals(table, "G96", 2024, observations::STATION_TABLE_MIN_RESIDUALS);
    table.add_residual("G96", 2026, 2.0, 2.0);
    const auto sigmas = table.sigmas("G96", 2026);
    ASSERT_TRUE(sigmas.has_value());
    const double count = observations::STATION_TABLE_MIN_RESIDUALS;
    EXPECT_NEAR(sigmas->ra_arcsec,
                std::sqrt((count * 0.3 * 0.3 + 2.0 * 2.0) / (count + 1)),
                1e-12);
    EXPECT_FALSE(table.sigmas("I41", 2026).has_value());
}

TEST(StationWeightTable, LargeResidualsAreNotCounted) {
    StationWeightTable table;
    table.add_residual("F51", 2025, 10.0, 0.1);
    EXPECT_EQ(table.residual_count(), 0u);
}

TEST(StationWeightTable, FileKeepsSumsAndCountedObjects) {
    const auto path = temporary("astdyn_station_weights.txt");
    StationWeightTable table;
    add_residuals(table, "F51", 2025, observations::STATION_TABLE_MIN_RESIDUALS);
    table.set_last_counted_mjd("9091", 61200.25);
    ASSERT_TRUE(table.write(path.string()));
    const auto read = StationWeightTable::read(path.string());
    std::filesystem::remove(path);
    EXPECT_EQ(read.residual_count(), table.residual_count());
    EXPECT_NEAR(read.sigmas("F51", 2025)->dec_arcsec, 0.4, 1e-6);
    EXPECT_NEAR(read.last_counted_mjd("9091"), 61200.25, 1e-7);
    EXPECT_EQ(read.last_counted_mjd("3930"), 0.0);
}

TEST(StationWeightTable, MissingFileIsAnEmptyTableAndOtherFilesAreRefused) {
    EXPECT_EQ(StationWeightTable::read(temporary("astdyn_none.txt").string())
                  .residual_count(),
              0u);
    const auto path = temporary("astdyn_not_a_table.txt");
    std::ofstream(path) << "something else\n";
    EXPECT_THROW(StationWeightTable::read(path.string()), std::runtime_error);
    std::filesystem::remove(path);
}

TEST(StationWeightTable, ObservationsTakeTheSigmasOfTheirStationAndYear) {
    StationWeightTable table;
    add_residuals(table, "F51", 2025, observations::STATION_TABLE_MIN_RESIDUALS);
    std::vector<observations::OpticalObservation> observations(2);
    observations[0].observatory_code = "F51";
    observations[0].time = time::EpochUTC::from_mjd(60800.0);  // 2025-05
    observations[1].observatory_code = "J95";
    observations[1].time = observations[0].time;
    EXPECT_EQ(table.apply(observations, 2.0), 1u);
    EXPECT_NEAR(observations[0].sigma_ra.to_arcsec(), 0.6, 1e-12);
    EXPECT_NEAR(observations[1].sigma_ra.to_arcsec(),
                observations::OpticalObservation().sigma_ra.to_arcsec(), 0.0);
}

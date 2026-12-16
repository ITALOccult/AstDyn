/**
 * @file test_tess_sector_bias.cpp
 * @brief Removal of the bias common to a TESS sector.
 */

#include <gtest/gtest.h>

#include <astdyn/core/Constants.hpp>
#include <astdyn/observations/TessSectorBias.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>

using namespace astdyn;
using observations::OpticalObservation;
using observations::TessSectorBiasTable;

namespace {

constexpr double DEC_DEG = 60.0;

std::string table_file() {
    const auto path =
        std::filesystem::temp_directory_path() / "tess_sector_bias_test.csv";
    std::ofstream(path)
        << "sector,start_mjd_utc,end_mjd_utc,bias_ra_arcsec,bias_dec_arcsec\n"
        << "4,58410.0,58436.0,0.0,-0.2\n"
        << "27,59035.0,59060.0,0.1,0.0\n";
    return path.string();
}

OpticalObservation observation_at(const std::string& station, double mjd) {
    OpticalObservation obs;
    obs.observatory_code = station;
    obs.time = time::EpochUTC::from_mjd(mjd);
    obs.ra = astrometry::RightAscension::from_rad(1.0);
    obs.dec = astrometry::Declination::from_rad(DEC_DEG * constants::DEG_TO_RAD);
    return obs;
}

double arcsec(double rad) { return rad / constants::ARCSEC_TO_RAD; }

}  // namespace

TEST(TessSectorBias, SectorBiasIsTakenOutOfTessOnly) {
    const auto table = TessSectorBiasTable::read(table_file());
    std::vector<OpticalObservation> obs{observation_at("C57", 58420.0),
                                        observation_at("C57", 59040.0),
                                        observation_at("F51", 58420.0),
                                        observation_at("C57", 58500.0)};
    EXPECT_EQ(table.remove_from(obs), 2);
    const double dec_rad = DEC_DEG * constants::DEG_TO_RAD;
    EXPECT_NEAR(arcsec(obs[0].dec.to_rad() - dec_rad), 0.2, 1e-9);
    EXPECT_NEAR(arcsec(obs[1].ra.to_rad() - 1.0) * std::cos(dec_rad), -0.1,
                1e-9);
    EXPECT_DOUBLE_EQ(obs[2].dec.to_rad(), dec_rad);
    EXPECT_DOUBLE_EQ(obs[3].ra.to_rad(), 1.0);
}

TEST(TessSectorBias, MissingTableIsAnError) {
    EXPECT_THROW(TessSectorBiasTable::read("/nonexistent/tess.csv"),
                 std::runtime_error);
}

/**
 * @file test_catalog_debiasing.cpp
 * @brief JPL catalogue debiasing (Eggl et al. 2020) and its HEALPix grid.
 */

#include <gtest/gtest.h>

#include <astdyn/core/Constants.hpp>
#include <astdyn/observations/CatalogDebiasing.hpp>
#include <astdyn/observations/HealpixRing.hpp>
#include <filesystem>
#include <fstream>

#include "unique_temp_folder.hpp"

using namespace astdyn;
using observations::JplCatalogDebiasing;
using observations::OpticalObservation;
namespace healpix = observations::healpix;

namespace {

/// Tile centres of tiles.dat (debias_2018.tgz, NSIDE 64).
struct Tile {
    int pixel;
    double ra_rad;
    double dec_rad;
};
constexpr Tile TILES[] = {{0, 0.785398, 1.558038},
                          {1000, 5.462087, 1.289196},
                          {20000, 3.939263, 0.188616},
                          {30001, 4.344234, -0.220533},
                          {49151, 5.497787, -1.558038}};
constexpr int JPL_NSIDE = 64;
constexpr double TOLERANCE_ARCSEC = 1e-6;
constexpr double DEC_RAD = 0.5;

/// NSIDE 1 (12 pixels), catalogues 'c' and 'V': 'c' has the same offsets
/// everywhere, 0.1" in RA*cos(Dec), -0.2" in Dec, and 10 mas/yr in Dec.
std::string table_file() {
    const auto folder =
        astdyn::testing::unique_temp_folder("catalog_debiasing");
    std::filesystem::create_directories(folder);
    const auto path = folder / "table.dat";
    std::ofstream out(path);
    out << "! NSIDE= 1\n! Catalogs in this file (MPC designation):\n! c V\n";
    for (int pixel = 0; pixel < healpix::pixel_count(1); ++pixel)
        out << "0.1 -0.2 0.0 10.0 0.0 0.0 0.0 0.0\n";
    return path.string();
}

OpticalObservation observation(char letter, double mjd) {
    OpticalObservation obs;
    obs.catalog_letter = letter;
    obs.time = time::EpochUTC::from_mjd(mjd);
    obs.ra = astrometry::RightAscension::from_rad(1.0);
    obs.dec = astrometry::Declination::from_rad(DEC_RAD);
    return obs;
}

}  // namespace

TEST(CatalogDebiasing, PixelsMatchTheTilesOfJpl) {
    for (const auto& tile : TILES)
        EXPECT_EQ(healpix::ring_pixel(JPL_NSIDE, tile.ra_rad, tile.dec_rad),
                  tile.pixel);
}

TEST(CatalogDebiasing, CorrectionDriftsWithTheProperMotion) {
    const auto table = JplCatalogDebiasing::read(table_file());
    const double ten_years_mjd =
        constants::MJD2000 + 10.0 * constants::DAYS_PER_YEAR;
    const auto c = table.correction('c', 1.0, DEC_RAD, ten_years_mjd);
    ASSERT_TRUE(c.has_value());
    EXPECT_NEAR(c->ra_arcsec, 0.1, TOLERANCE_ARCSEC);
    EXPECT_NEAR(c->dec_arcsec, -0.1, TOLERANCE_ARCSEC);
    EXPECT_FALSE(table.correction('q', 1.0, DEC_RAD, ten_years_mjd));
}

TEST(CatalogDebiasing, ReplacesTheFcct14Bias) {
    const auto table = JplCatalogDebiasing::read(table_file());
    std::vector<OpticalObservation> obs{observation('c', constants::MJD2000),
                                        observation('q', constants::MJD2000)};
    obs[1].catalog_bias_dec_arcsec = 0.3;
    const double dec_rad = obs[1].dec.to_rad();
    EXPECT_EQ(table.debias(obs), 1);
    EXPECT_NEAR((obs[0].dec.to_rad() - DEC_RAD) / constants::ARCSEC_TO_RAD,
                0.2, TOLERANCE_ARCSEC);
    EXPECT_NEAR((obs[1].dec.to_rad() - dec_rad) / constants::ARCSEC_TO_RAD,
                0.3, TOLERANCE_ARCSEC);
}

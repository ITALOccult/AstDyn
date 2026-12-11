// Local SQLite star catalog (ioccultcalc --catalog-type sqlite_dr3).
#include <astdyn/catalog/gaia/gaia_sqlite_catalog.h>
#include <gtest/gtest.h>
#include <sqlite3.h>

#include <filesystem>
#include <string>

namespace {

using ioc::gaia::GaiaSqliteCatalog;

constexpr double kRingDec = 86.5;
constexpr int kRingStars = 72;

// A test-only catalog: one ring of stars around the north celestial pole,
// with the same tables as the distributed catalog.
std::string polar_ring_catalog() {
    const auto path =
        std::filesystem::temp_directory_path() / "astdyn_polar_ring.db";
    std::filesystem::remove(path);
    sqlite3* db = nullptr;
    sqlite3_open(path.string().c_str(), &db);
    sqlite3_exec(db,
                 "CREATE TABLE stars (sid INTEGER PRIMARY KEY, ra REAL, dec "
                 "REAL, pmra REAL, pmdec REAL, plx REAL, mag REAL, ruwe REAL, "
                 "name TEXT, bayer TEXT, flam INTEGER, const TEXT, hd INTEGER, "
                 "hip INTEGER, sao INTEGER);"
                 "CREATE VIRTUAL TABLE stars_spatial USING rtree(id, min_ra, "
                 "max_ra, min_dec, max_dec);",
                 nullptr, nullptr, nullptr);
    for (int i = 0; i < kRingStars; ++i) {
        const double ra = 360.0 * i / kRingStars;
        const std::string values = std::to_string(i + 1) + ", " +
                                   std::to_string(ra) + ", " +
                                   std::to_string(kRingDec);
        sqlite3_exec(db,
                     ("INSERT INTO stars VALUES (" + values +
                      ", 0, 0, 1, 10, 1, NULL, NULL, 0, NULL, 0, 0, 0);"
                      "INSERT INTO stars_spatial VALUES (" +
                      std::to_string(i + 1) + ", " + std::to_string(ra) +
                      ", " + std::to_string(ra) + ", " +
                      std::to_string(kRingDec) + ", " +
                      std::to_string(kRingDec) + ");")
                         .c_str(),
                     nullptr, nullptr, nullptr);
    }
    sqlite3_close(db);
    return path.string();
}

}  // namespace

// A polar cone covers every RA, so the catalog caches the whole declination
// band for the next segments of the corridor: each of them must find the
// same stars as a catalog that has never been asked before.
TEST(GaiaSqliteCatalog, PolarBandCacheGivesTheSameStarsAsAFreshQuery) {
    const std::string path = polar_ring_catalog();
    GaiaSqliteCatalog reused(path);
    for (double ra_deg = 0.0; ra_deg < 360.0; ra_deg += 45.0) {
        GaiaSqliteCatalog fresh(path);
        const auto expected = fresh.queryCone(ra_deg, 89.0, 3.2, 21.0);
        const auto found = reused.queryCone(ra_deg, 89.0, 3.2, 21.0);
        ASSERT_FALSE(expected.empty());
        EXPECT_EQ(found.size(), expected.size()) << "RA " << ra_deg;
    }
}

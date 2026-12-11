/**
 * @file test_unified_corridor_seam.cpp
 * @brief Corridor queries of UnifiedGaiaCatalog across RA 0h.
 *
 * Regression: the covering cones were interpolated linearly in RA, so a
 * corridor from RA 358 to 2 deg was covered through RA 180 and found no
 * star near 0h. Cone centres outside [0, 360) are also normalised.
 */
#include <astdyn/catalog/gaia/unified_gaia_catalog.h>
#include <gtest/gtest.h>
#include <sqlite3.h>

#include <cmath>
#include <filesystem>
#include <string>

namespace {

using ioc::gaia::UnifiedGaiaCatalog;

constexpr int kStars = 61;
constexpr double kFirstRaDeg = 357.0;
constexpr double kStepDeg = 0.1;

double star_ra_deg(int i) {
    return std::fmod(kFirstRaDeg + kStepDeg * i, 360.0);
}

// Test-only catalogue: stars on the equator from RA 357 to 3 deg. One file
// per test: ctest runs the tests of this suite in parallel.
std::string equator_catalog() {
    const auto* test =
        ::testing::UnitTest::GetInstance()->current_test_info();
    const auto path = std::filesystem::temp_directory_path() /
                      ("astdyn_seam_" + std::string(test->name()) + ".db");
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
    for (int i = 0; i < kStars; ++i) {
        const std::string id = std::to_string(i + 1);
        const std::string ra = std::to_string(star_ra_deg(i));
        sqlite3_exec(db,
                     ("INSERT INTO stars VALUES (" + id + ", " + ra +
                      ", 0, 0, 0, 1, 10, 1, NULL, NULL, 0, NULL, 0, 0, 0);"
                      "INSERT INTO stars_spatial VALUES (" + id + ", " + ra +
                      ", " + ra + ", 0, 0);")
                         .c_str(),
                     nullptr, nullptr, nullptr);
    }
    sqlite3_close(db);
    return path.string();
}

int stars_within_two_deg_of_zero() {
    int count = 0;
    for (int i = 0; i < kStars; ++i) {
        const double ra = star_ra_deg(i);
        if (std::abs(std::remainder(ra, 360.0)) <= 2.0 + 1e-9) ++count;
    }
    return count;
}

class UnifiedCorridorSeam : public ::testing::Test {
protected:
    void SetUp() override {
        ASSERT_TRUE(UnifiedGaiaCatalog::initialize(
            "{\"catalog_type\":\"sqlite_dr3\",\"sqlite_file_path\":\"" +
            equator_catalog() + "\"}"));
    }
    void TearDown() override { UnifiedGaiaCatalog::shutdown(); }

    static std::size_t corridor_count(double ra_from, double ra_to) {
        ioc::gaia::CorridorQueryParams corridor;
        corridor.path = {{ra_from, 0.0}, {ra_to, 0.0}};
        corridor.width = 0.05;
        corridor.max_magnitude = 99.0;
        return UnifiedGaiaCatalog::getInstance()
            .queryCorridor(corridor)
            .size();
    }
};

}  // namespace

TEST_F(UnifiedCorridorSeam, CorridorAcrossZeroHoursFindsEveryStar) {
    const auto expected =
        static_cast<std::size_t>(stars_within_two_deg_of_zero());
    EXPECT_EQ(corridor_count(358.0, 2.0), expected);
    EXPECT_EQ(corridor_count(2.0, 358.0), expected);
    EXPECT_EQ(corridor_count(-2.0, 2.0), expected);
    EXPECT_EQ(corridor_count(358.0, 362.0), expected);
}

TEST_F(UnifiedCorridorSeam, ConeCentreOutsideTheCircleIsNormalised) {
    ioc::gaia::QueryParams cone;
    cone.ra_center = 360.5;
    cone.dec_center = 0.0;
    cone.radius = 0.25;
    cone.max_magnitude = 99.0;
    const auto beyond = UnifiedGaiaCatalog::getInstance().queryCone(cone);
    cone.ra_center = 0.5;
    const auto inside = UnifiedGaiaCatalog::getInstance().queryCone(cone);
    EXPECT_EQ(beyond.size(), inside.size());
    EXPECT_FALSE(inside.empty());
}

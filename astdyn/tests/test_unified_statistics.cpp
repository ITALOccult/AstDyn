// UnifiedGaiaCatalog::getStatistics reports only what it measures.
#include <astdyn/catalog/gaia/unified_gaia_catalog.h>
#include <gtest/gtest.h>
#include <sqlite3.h>

#include <filesystem>
#include <string>

using ioc::gaia::UnifiedGaiaCatalog;

namespace {

// Test-only empty SQLite catalogue.
std::string empty_catalog() {
    const auto path =
        std::filesystem::temp_directory_path() / "astdyn_unified_stats.db";
    std::filesystem::remove(path);
    sqlite3* db = nullptr;
    sqlite3_open(path.string().c_str(), &db);
    sqlite3_exec(db,
                 "CREATE TABLE stars (sid INTEGER PRIMARY KEY, ra REAL, dec "
                 "REAL, pmra REAL, pmdec REAL, plx REAL, mag REAL, ruwe REAL, "
                 "name TEXT, bayer TEXT, flam INTEGER, const TEXT, hd INTEGER, "
                 "hip INTEGER, sao INTEGER);",
                 nullptr, nullptr, nullptr);
    sqlite3_close(db);
    return path.string();
}

}  // namespace

TEST(UnifiedStatistics, UnmeasuredCacheFiguresAreZero) {
    ASSERT_TRUE(UnifiedGaiaCatalog::initialize(
        "{\"catalog_type\":\"sqlite_dr3\",\"sqlite_file_path\":\"" +
        empty_catalog() + "\"}"));
    const auto stats = UnifiedGaiaCatalog::getInstance().getStatistics();
    UnifiedGaiaCatalog::shutdown();
    EXPECT_EQ(stats.cache_hit_rate, 0.0);
    EXPECT_EQ(stats.memory_used_mb, 0U);
    EXPECT_EQ(stats.disk_cache_used_mb, 0U);
}

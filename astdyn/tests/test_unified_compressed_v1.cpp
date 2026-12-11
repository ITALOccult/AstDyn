// UnifiedGaiaCatalog "compressed_v2" falls back to the V1 reader when the
// file is a V1 catalogue (GAIA18 magic).
#include <astdyn/catalog/gaia/gaia_mag18_format.h>
#include <astdyn/catalog/gaia/unified_gaia_catalog.h>
#include <gtest/gtest.h>
#include <zlib.h>

#include <cstring>
#include <filesystem>
#include <string>

using ioc::gaia::UnifiedGaiaCatalog;

namespace {

constexpr std::uint64_t kSourceId = 4242;
constexpr double kRaDeg = 10.0;
constexpr double kDecDeg = 5.0;
constexpr double kGMag = 12.5;

// Test-only V1 catalogue with one star.
std::string one_star_v1_catalog() {
    const auto path =
        std::filesystem::temp_directory_path() / "astdyn_unified_v1.cat.gz";
    ioc_gaialib::Mag18CatalogHeader header{};
    std::memcpy(header.magic, "GAIA18", 6);
    header.version = 1;
    header.total_stars = 1;
    header.mag_limit = 18.0;
    header.data_offset = sizeof(header);
    header.data_size = sizeof(ioc_gaialib::Mag18Record);
    const ioc_gaialib::Mag18Record record{kSourceId, kRaDeg, kDecDeg,
                                          kGMag,     13.0,   12.0,
                                          1.5F};
    gzFile file = gzopen(path.string().c_str(), "wb");
    gzwrite(file, &header, sizeof(header));
    gzwrite(file, &record, sizeof(record));
    gzclose(file);
    return path.string();
}

}  // namespace

TEST(UnifiedCompressedV1, V1FileIsOpenedByTheFallbackReader) {
    ASSERT_TRUE(UnifiedGaiaCatalog::initialize(
        "{\"catalog_type\":\"compressed_v2\",\"compressed_file_path\":\"" +
        one_star_v1_catalog() + "\"}"));
    auto star = UnifiedGaiaCatalog::getInstance().queryBySourceId(kSourceId);
    UnifiedGaiaCatalog::shutdown();
    ASSERT_TRUE(star.has_value());
    EXPECT_DOUBLE_EQ(star->ra, kRaDeg);
    EXPECT_DOUBLE_EQ(star->dec, kDecDeg);
}

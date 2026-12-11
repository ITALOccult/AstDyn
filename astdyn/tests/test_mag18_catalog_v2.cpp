// Compressed Gaia catalogue, format V2 (UnifiedGaiaCatalog "compressed_v2").
#include <astdyn/catalog/gaia/gaia_mag18_catalog_v2.h>
#include <gtest/gtest.h>
#include <zlib.h>

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#pragma GCC diagnostic ignored "-Wdeprecated-declarations"

namespace {

using ioc::gaia::ChunkInfo;
using ioc::gaia::HEALPixIndexEntry;
using ioc::gaia::Mag18CatalogHeaderV2;
using ioc::gaia::Mag18CatalogV2;
using ioc::gaia::Mag18RecordV2;

constexpr int kStars = 3;
constexpr unsigned long long kFirstSourceId = 1000;
// All three stars fall in NESTED pixel 18112 of NSIDE 64 (healpy 1.20.1:
// ang2pix(64, radians(89.5), radians(11.0), nest=True)).
constexpr double kStarRa = 11.0;
constexpr double kStarDec = 0.5;
constexpr double kStarStep = 0.0001;
constexpr uint32_t kStarPixel = 18112;

// A test-only catalogue: three stars sorted by source_id, one pixel, one
// zlib chunk, laid out as gaia_mag18_format_v2.h describes.
std::string tiny_catalogue() {
    std::vector<Mag18RecordV2> records(kStars);
    for (int i = 0; i < kStars; ++i) {
        records[i] = {};
        records[i].source_id = kFirstSourceId + i;
        records[i].ra = kStarRa + kStarStep * i;
        records[i].dec = kStarDec;
        records[i].g_mag = 12.0f;
    }
    const uLong raw_size = sizeof(Mag18RecordV2) * kStars;
    std::vector<Bytef> packed(compressBound(raw_size));
    uLongf packed_size = packed.size();
    compress(packed.data(), &packed_size,
             reinterpret_cast<const Bytef*>(records.data()), raw_size);

    Mag18CatalogHeaderV2 header{};
    std::memcpy(header.magic, "GAIA18V2", sizeof(header.magic));
    header.version = 2;
    header.total_stars = kStars;
    header.total_chunks = 1;
    header.stars_per_chunk = kStars;
    header.healpix_nside = 64;
    header.num_healpix_pixels = 1;
    header.healpix_index_offset = sizeof(header);
    header.chunk_index_offset = sizeof(header) + sizeof(HEALPixIndexEntry);
    header.data_offset = header.chunk_index_offset + sizeof(ChunkInfo);
    const HEALPixIndexEntry pixel{kStarPixel, 0, kStars, 0};
    const ChunkInfo chunk{0, 0, kStars, static_cast<uint32_t>(packed_size),
                          header.data_offset,
                          static_cast<uint32_t>(raw_size), 0};

    // One file per test: ctest runs the tests of this suite in parallel.
    const auto* test =
        ::testing::UnitTest::GetInstance()->current_test_info();
    const auto path = std::filesystem::temp_directory_path() /
                      ("astdyn_tiny_" + std::string(test->name()) +
                       ".mag18v2");
    FILE* out = std::fopen(path.string().c_str(), "wb");
    std::fwrite(&header, sizeof(header), 1, out);
    std::fwrite(&pixel, sizeof(pixel), 1, out);
    std::fwrite(&chunk, sizeof(chunk), 1, out);
    std::fwrite(packed.data(), 1, packed_size, out);
    std::fclose(out);
    return path.string();
}

}  // namespace

// The first read of a chunk returned the records it had just moved into the
// cache, i.e. nothing: every first look-up of a chunk failed.
TEST(Mag18CatalogV2, FindsAStarOnTheFirstReadOfItsChunk) {
    Mag18CatalogV2 catalogue(tiny_catalogue());
    const auto star = catalogue.queryBySourceId(kFirstSourceId + 1);
    ASSERT_TRUE(star.has_value());
    EXPECT_DOUBLE_EQ(star->ra, kStarRa + kStarStep);
}

// The cone radius, in degrees, was converted to radians twice: every cone
// shrank to the pixels next to its centre.
TEST(Mag18CatalogV2, PixelsInConeGrowWithTheRadius) {
    Mag18CatalogV2 catalogue(tiny_catalogue());
    const auto narrow = catalogue.getPixelsInCone(100.0, 10.0, 0.1);
    const auto wide = catalogue.getPixelsInCone(100.0, 10.0, 10.0);
    EXPECT_GT(wide.size(), 10 * narrow.size());
}

// Pixel numbers and centres were not those of the NESTED scheme the format
// declares (37% of directions mapped to a pixel whose "centre" was more
// than 2 deg away). Reference values: healpy 1.20.1, NSIDE 64, nest=True.
TEST(Mag18CatalogV2, NumbersPixelsAsHealpyNested) {
    Mag18CatalogV2 catalogue(tiny_catalogue());
    EXPECT_EQ(catalogue.getHEALPixPixel(11.0, 0.5), 18112u);
    EXPECT_EQ(catalogue.getHEALPixPixel(100.0, 45.0), 6854u);
    EXPECT_EQ(catalogue.getHEALPixPixel(200.0, -60.0), 41707u);
    EXPECT_EQ(catalogue.getHEALPixPixel(359.5, 10.0), 19605u);
    EXPECT_EQ(catalogue.getHEALPixPixel(45.0, 88.0), 4092u);
    EXPECT_EQ(catalogue.getHEALPixPixel(300.0, -85.0), 45092u);
    EXPECT_EQ(catalogue.getHEALPixPixel(0.0, 0.0), 19456u);
    EXPECT_EQ(catalogue.getHEALPixPixel(270.0, 41.8), 32767u);
}

// A star 2 deg from the centre of a 3 deg cone.
TEST(Mag18CatalogV2, FindsStarsInsideAWideCone) {
    Mag18CatalogV2 catalogue(tiny_catalogue());
    catalogue.disableParallelProcessing();
    EXPECT_EQ(catalogue.queryCone(13.0, 0.5, 3.0).size(),
              static_cast<size_t>(kStars));
    EXPECT_TRUE(catalogue.queryCone(13.0, 0.5, 1.5).empty());
}

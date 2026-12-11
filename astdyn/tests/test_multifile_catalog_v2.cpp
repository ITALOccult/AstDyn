// Multi-file Gaia catalogue V2 (UnifiedGaiaCatalog "multifile_v2").
#include <astdyn/catalog/gaia/concurrent_multifile_catalog_v2.h>
#include <gtest/gtest.h>

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>

namespace {

using ioc::gaia::ConcurrentMultiFileCatalogV2;
using ioc::gaia::Mag18CatalogHeaderV2;
using ioc::gaia::Mag18RecordV2;

constexpr double kStarRa = 30.0;
constexpr double kStarDec = -20.0;
constexpr unsigned long long kSourceId = 4242;

// A test-only catalogue: one star in one chunk, with an empty pixel index
// (the reader then scans every chunk).
std::string one_star_catalogue() {
    const auto dir =
        std::filesystem::temp_directory_path() / "astdyn_one_star_multifile";
    std::filesystem::create_directories(dir / "chunks");
    Mag18CatalogHeaderV2 header{};
    std::memcpy(header.magic, "GAIA18V2", sizeof(header.magic));
    header.version = 2;
    header.total_stars = 1;
    header.total_chunks = 1;
    header.healpix_nside = 64;
    std::ofstream(dir / "metadata.dat", std::ios::binary)
        .write(reinterpret_cast<const char*>(&header), sizeof(header));
    Mag18RecordV2 star{};
    star.source_id = kSourceId;
    star.ra = kStarRa;
    star.dec = kStarDec;
    std::ofstream(dir / "chunks" / "chunk_000.dat", std::ios::binary)
        .write(reinterpret_cast<const char*>(&star), sizeof(star));
    return dir.string();
}

}  // namespace

// A zero radius made the pixel sampling step zero: the cone search never
// returned.
TEST(MultiFileCatalogV2, AnswersAConeOfZeroRadius) {
    ConcurrentMultiFileCatalogV2 catalogue(one_star_catalogue());
    const auto stars = catalogue.queryCone(kStarRa, kStarDec, 0.0);
    ASSERT_EQ(stars.size(), 1u);
    EXPECT_EQ(stars[0].source_id, kSourceId);
}

namespace {

// Test-only catalogue of 1001 chunks: 0-999 empty, the star in chunk 1000.
std::string thousand_chunk_catalogue() {
    const auto dir = std::filesystem::temp_directory_path() /
                     "astdyn_thousand_chunk_multifile";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir / "chunks");
    Mag18CatalogHeaderV2 header{};
    std::memcpy(header.magic, "GAIA18V2", sizeof(header.magic));
    header.version = 2;
    header.total_stars = 1;
    header.total_chunks = 1001;
    header.healpix_nside = 64;
    std::ofstream(dir / "metadata.dat", std::ios::binary)
        .write(reinterpret_cast<const char*>(&header), sizeof(header));
    for (int chunk = 0; chunk < 1000; ++chunk) {
        char name[32];
        std::snprintf(name, sizeof(name), "chunk_%03d.dat", chunk);
        std::ofstream(dir / "chunks" / name, std::ios::binary);
    }
    Mag18RecordV2 star{};
    star.source_id = kSourceId;
    star.ra = kStarRa;
    star.dec = kStarDec;
    std::ofstream(dir / "chunks" / "chunk_1000.dat", std::ios::binary)
        .write(reinterpret_cast<const char*>(&star), sizeof(star));
    return dir.string();
}

}  // namespace

// The chunk file name was padded to 3 digits with a negative count from
// chunk 1000 on: std::length_error instead of chunk_1000.dat.
TEST(MultiFileCatalogV2, ReadsChunksFromNumberOneThousandOn) {
    ConcurrentMultiFileCatalogV2 catalogue(thousand_chunk_catalogue());
    const auto star = catalogue.queryBySourceId(kSourceId);
    ASSERT_TRUE(star.has_value());
    EXPECT_EQ(star->source_id, kSourceId);
}

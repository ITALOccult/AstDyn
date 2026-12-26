/**
 * @file gaia_mag18_format_v2.h
 * @brief File format of the compressed Gaia mag-18 catalog (version 2)
 *
 * Binary layout only: structures and their sizes, no functions.
 */
#ifndef GAIA_MAG18_FORMAT_V2_H
#define GAIA_MAG18_FORMAT_V2_H

#include <cstddef>
#include <cstdint>

namespace ioc {
namespace gaia {

/**
 * @brief Gaia Mag18 Catalog V2 - Optimized version with HEALPix spatial index
 * @deprecated Use UnifiedGaiaCatalog with "compressed_v2" configuration
 * instead.
 *
 * Major improvements over V1:
 * - HEALPix NSIDE=64 spatial index for 100-300x faster cone searches
 * - Chunk-based compression (1M records/chunk) for 5x faster random access
 * - Extended 80-byte record format with proper motion and quality flags
 *
 * Performance targets:
 * - Cone search 0.5°: 50 ms (vs 15 sec in V1)
 * - Cone search 5°: 500 ms (vs 48 sec in V1)
 * - Query source_id: <1 ms (unchanged)
 *
 * File size: ~14 GB (vs 9 GB in V1, +55% for extended data)
 */

/**
 * @brief Extended record format with proper motion and quality parameters
 * Total: 84 bytes per star (with 4-byte alignment)
 */
#pragma pack(push, 4)
/// Bytes 0-23: star and place.
struct Mag18RecordPlace {
    uint64_t source_id;  // 8 bytes - Gaia DR3 source_id
    double ra;           // 8 bytes - Right Ascension (degrees)
    double dec;          // 8 bytes - Declination (degrees)
};

/// Bytes 24-51: magnitudes, errors and colour.
struct Mag18RecordPhotometry {
    // Photometry (28 bytes)
    float g_mag;         // 4 bytes - G magnitude
    float bp_mag;        // 4 bytes - BP magnitude
    float rp_mag;        // 4 bytes - RP magnitude
    float g_mag_error;   // 4 bytes - G magnitude error
    float bp_mag_error;  // 4 bytes - BP magnitude error
    float rp_mag_error;  // 4 bytes - RP magnitude error
    float bp_rp;         // 4 bytes - BP-RP color
};

/// Bytes 52-71: parallax and proper motion.
struct Mag18RecordAstrometry {
    // Astrometry (20 bytes)
    float parallax;        // 4 bytes - Parallax (mas)
    float parallax_error;  // 4 bytes - Parallax error (mas)
    float pmra;            // 4 bytes - Proper motion RA (mas/yr)
    float pmdec;           // 4 bytes - Proper motion Dec (mas/yr)
    float pmra_error;      // 4 bytes - PM RA error (mas/yr)
};

struct Mag18RecordV2 : Mag18RecordPlace,
                       Mag18RecordPhotometry,
                       Mag18RecordAstrometry {
    // Quality (8 bytes)
    float ruwe;              // 4 bytes - Renormalized Unit Weight Error
    uint16_t phot_bp_n_obs;  // 2 bytes - Number of BP observations
    uint16_t phot_rp_n_obs;  // 2 bytes - Number of RP observations

    // HEALPix pixel (4 bytes)
    uint32_t healpix_pixel;  // NSIDE=64, NESTED scheme
};
#pragma pack(pop)

// Static assertion to verify correct structure size
static_assert(sizeof(Mag18RecordV2) == 84,
              "Mag18RecordV2 must be exactly 84 bytes");

/**
 * @brief HEALPix index entry - OLD format (deprecated, kept for compatibility)
 */
#pragma pack(push, 4)
struct HEALPixIndexEntry {
    uint32_t pixel_id;        // HEALPix pixel number (NSIDE=64, NESTED)
    uint64_t first_star_idx;  // Index of first star in this pixel
    uint32_t num_stars;       // Number of stars in this pixel
    uint32_t reserved;        // Reserved for future use
};
#pragma pack(pop)

// Static assertion for HEALPixIndexEntry size
static_assert(sizeof(HEALPixIndexEntry) == 20,
              "HEALPixIndexEntry must be exactly 20 bytes");

/**
 * @brief NEW HEALPix index entry - maps pixel to chunks (16 bytes)
 * This format is more efficient as stars are stored sorted by source_id, not by
 * pixel
 */
#pragma pack(push, 4)
struct PixelChunkEntry {
    uint32_t pixel_id;    // HEALPix pixel number (NSIDE=64, NESTED)
    uint32_t num_chunks;  // Number of chunks containing stars in this pixel
    uint64_t chunk_list_offset;  // Offset into chunk list array (in elements,
                                 // not bytes)
};
#pragma pack(pop)

static_assert(sizeof(PixelChunkEntry) == 16,
              "PixelChunkEntry must be exactly 16 bytes");

/**
 * @brief Chunk compression info - one per chunk (40 bytes)
 */
struct ChunkInfo {
    uint64_t chunk_id;           // Chunk number (0-based)
    uint64_t first_star_idx;     // Global index of first star in chunk
    uint32_t num_stars;          // Number of stars in this chunk
    uint32_t compressed_size;    // Size of compressed data (bytes)
    uint64_t file_offset;        // Offset in file where compressed chunk starts
    uint32_t uncompressed_size;  // Original size before compression
    uint32_t reserved;           // Reserved for future use
};

/**
 * @brief Catalog header with spatial index
 * Total: 268 bytes (with 4-byte alignment)
 */
#pragma pack(push, 4)
/// Bytes 0-39: format and sizes.
struct Mag18HeaderCounts {
    char magic[8];          // "GAIA18V2"
    uint32_t version;       // Version number (2)
    uint32_t format_flags;  // Format options bitfield

    uint64_t total_stars;      // Total number of stars in catalog
    uint64_t total_chunks;     // Number of compressed chunks
    uint32_t stars_per_chunk;  // Stars per chunk (1,000,000)
    uint32_t healpix_nside;    // HEALPix NSIDE (64)
};

/// Bytes 40-79: magnitude and sky limits.
struct Mag18HeaderBounds {
    double mag_limit;         // Maximum G magnitude (18.0)
    double ra_min, ra_max;    // RA bounds
    double dec_min, dec_max;  // Dec bounds
};

/// Where the HEALPix index and the chunk index are.
struct Mag18HeaderIndexes {
    uint64_t header_size;           // Size of this header (268)
    uint64_t healpix_index_offset;  // Offset to HEALPix index
    uint64_t healpix_index_size;    // Size of HEALPix index (bytes)
    uint32_t num_healpix_pixels;    // Number of pixels with data

    uint64_t chunk_index_offset;  // Offset to chunk index
    uint64_t chunk_index_size;    // Size of chunk index (bytes)
};

/// Where the star data are.
struct Mag18HeaderData {
    uint64_t data_offset;  // Offset to compressed star data
    uint64_t data_size;    // Total size of compressed data
};

struct Mag18CatalogHeaderV2 : Mag18HeaderCounts,
                              Mag18HeaderBounds,
                              Mag18HeaderIndexes,
                              Mag18HeaderData {
    char creation_date[32];   // ISO 8601 date
    char source_catalog[32];  // Source catalog name (GRAPPA3E)
    char reserved[64];        // Reserved for future use
};
#pragma pack(pop)

// Static assertion for header size
static_assert(sizeof(Mag18CatalogHeaderV2) == 268,
              "Mag18CatalogHeaderV2 must be exactly 268 bytes");

/// Decompressed chunks kept in memory by Mag18CatalogV2.
inline constexpr std::size_t MAG18_V2_CACHED_CHUNKS = 10;

}  // namespace gaia
}  // namespace ioc

#endif  // GAIA_MAG18_FORMAT_V2_H

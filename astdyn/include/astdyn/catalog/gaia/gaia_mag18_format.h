/**
 * @file gaia_mag18_format.h
 * @brief File format of the compressed Gaia mag-18 catalog (version 1)
 *
 * Binary layout only: structures and their sizes, no functions.
 */
#ifndef IOC_GAIALIB_GAIA_MAG18_FORMAT_H
#define IOC_GAIALIB_GAIA_MAG18_FORMAT_H

#include <cstdint>

namespace ioc_gaialib {

/**
 * @brief Header for compressed catalog file
 */
#pragma pack(push, 1)
struct Mag18CatalogHeader {
    char magic[8];         // "GAIA18\0\0" (8 bytes)
    uint32_t version;      // Format version (1) (4 bytes)
    uint64_t total_stars;  // Total number of stars (8 bytes)
    double mag_limit;      // Magnitude limit (18.0) (8 bytes)
    uint64_t data_offset;  // Offset to compressed data (8 bytes)
    uint64_t data_size;    // Size of uncompressed data (8 bytes)
    uint8_t reserved[20];  // Reserved for future use (20 bytes) = 64 total
};
#pragma pack(pop)

static_assert(sizeof(Mag18CatalogHeader) == 64, "Header must be 64 bytes");

/**
 * @brief Binary record format (52 bytes per star)
 *
 * Optimized format preserving essential Gaia parameters:
 * - source_id: 8 bytes (uint64)
 * - RA: 8 bytes (double, degrees)
 * - Dec: 8 bytes (double, degrees)
 * - G mag: 8 bytes (double)
 * - BP mag: 8 bytes (double)
 * - RP mag: 8 bytes (double)
 * - Parallax: 4 bytes (float, mas)
 */
#pragma pack(push, 1)
struct Mag18Record {
    uint64_t source_id;
    double ra;
    double dec;
    double g_mag;
    double bp_mag;
    double rp_mag;
    float parallax;
};
#pragma pack(pop)

static_assert(sizeof(Mag18Record) == 52, "Record must be 52 bytes");

}  // namespace ioc_gaialib

#endif  // IOC_GAIALIB_GAIA_MAG18_FORMAT_H

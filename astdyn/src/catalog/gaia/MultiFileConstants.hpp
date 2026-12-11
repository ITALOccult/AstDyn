#pragma once
/// Fixed choices of the multi-file V2 catalogue reader.

#include <cstddef>

namespace ioc::gaia::multifile {

inline constexpr const char* METADATA_FILE = "/metadata.dat";
inline constexpr const char* CHUNK_PREFIX = "/chunks/chunk_";
inline constexpr const char* CHUNK_SUFFIX = ".dat";
/// Chunk numbers are written with at least three digits.
inline constexpr std::size_t CHUNK_DIGITS = 3;

/// A quarter of the cache is evicted when it is full.
inline constexpr std::size_t EVICTED_FRACTION = 4;
inline constexpr std::size_t BYTES_PER_MB = 1024 * 1024;
inline constexpr double PERCENT = 100.0;

inline constexpr double POLE_DEC_DEG = 90.0;
inline constexpr double FULL_CIRCLE_DEG = 360.0;
inline constexpr double HALF_CIRCLE_DEG = 180.0;
/// Below this cos(dec) the RA window spans the whole circle.
inline constexpr double MIN_COS_DEC = 0.01;
/// Pixels are sampled every half pixel, or a third of the radius.
inline constexpr double RADIUS_SAMPLES = 3.0;
/// A pixel spans about 180 / (4 NSIDE) degrees.
inline constexpr double PIXEL_SPAN_DIVISOR = 4.0;

/// Pixel numbering of rebuild_healpix_index.cpp (not the standard one).
inline constexpr double POLAR_CAP_Z = 2.0 / 3.0;
inline constexpr double HALF = 0.5;
inline constexpr double EQUATORIAL_Z_SCALE = 0.75;
inline constexpr double CAP_AREA_FACTOR = 3.0;
inline constexpr int RING_PIXELS_FACTOR = 4;
inline constexpr int SOUTH_FACE_OFFSET = 8;

}  // namespace ioc::gaia::multifile

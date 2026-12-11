#pragma once
/// Fixed choices of the Mag18 V2 catalogue reader.

#include <cstddef>
#include <cstdint>

namespace ioc::gaia::mag18_v2 {

inline constexpr const char* MAGIC = "GAIA18V2";
inline constexpr std::size_t MAGIC_LENGTH = 8;
inline constexpr uint32_t FORMAT_VERSION = 2;

/// Cones over fewer pixels are scanned sequentially.
inline constexpr std::size_t MIN_PARALLEL_PIXELS = 4;
/// Threads when OpenMP reports none.
inline constexpr std::size_t FALLBACK_THREADS = 4;

inline constexpr double PI = 3.14159265358979323846;
inline constexpr double DEG2RAD = PI / 180.0;
inline constexpr double RAD2DEG = 180.0 / PI;
inline constexpr double RIGHT_ANGLE_DEG = 90.0;

/// A pixel is about sqrt(4 pi / npix) wide; 1.5 of it is a safety margin.
inline constexpr double FULL_SPHERE_FACTOR = 4.0;
inline constexpr double PIXEL_SIZE_MARGIN = 1.5;
inline constexpr uint32_t BASE_PIXELS = 12;

}  // namespace ioc::gaia::mag18_v2

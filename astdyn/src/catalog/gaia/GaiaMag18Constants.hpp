/**
 * @file GaiaMag18Constants.hpp
 * @brief Signature of the compressed mag<=18 catalog and query defaults.
 */
#ifndef IOC_GAIALIB_GAIA_MAG18_CONSTANTS_HPP
#define IOC_GAIALIB_GAIA_MAG18_CONSTANTS_HPP

#include <cstddef>
#include <cstdint>

namespace ioc_gaialib::mag18_format {

inline constexpr const char* MAGIC = "GAIA18";
inline constexpr std::size_t MAGIC_LENGTH = 6;
inline constexpr std::uint32_t FORMAT_VERSION = 1;

inline constexpr double PERCENT = 100.0;
inline constexpr double HALF_TURN_DEG = 180.0;

/// Room reserved for the results of an unlimited query.
inline constexpr std::size_t DEFAULT_RESULT_CAPACITY = 1000;

}  // namespace ioc_gaialib::mag18_format

#endif  // IOC_GAIALIB_GAIA_MAG18_CONSTANTS_HPP

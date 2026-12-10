/**
 * @file NetworkDefaults.hpp
 * @brief Defaults of the network clients (constants only).
 */
#ifndef ASTDYN_IO_NETWORK_DEFAULTS_HPP
#define ASTDYN_IO_NETWORK_DEFAULTS_HPP

namespace astdyn::io {

/// Timeout of a request to JPL Horizons or to the Minor Planet Center [s].
inline constexpr int DEFAULT_REQUEST_TIMEOUT_SECONDS = 30;

}  // namespace astdyn::io

#endif  // ASTDYN_IO_NETWORK_DEFAULTS_HPP

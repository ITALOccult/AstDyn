/**
 * @file NetworkDefaults.hpp
 * @brief Defaults of the network clients (constants only).
 */
#ifndef ASTDYN_IO_NETWORK_DEFAULTS_HPP
#define ASTDYN_IO_NETWORK_DEFAULTS_HPP

namespace astdyn::io {

/// Timeout of a request to JPL Horizons [s].
inline constexpr int DEFAULT_REQUEST_TIMEOUT_SECONDS = 30;

/// Minor Planet Center: observations and observatory codes. An object with
/// tens of thousands of observations takes longer than Horizons does.
inline constexpr const char* MPC_OBSERVATIONS_URL =
    "https://data.minorplanetcenter.net/api/get-obs";
inline constexpr const char* MPC_OBSERVATORIES_URL =
    "https://data.minorplanetcenter.net/api/obscodes";
inline constexpr long MPC_TIMEOUT_SECONDS = 300;

}  // namespace astdyn::io

#endif  // ASTDYN_IO_NETWORK_DEFAULTS_HPP

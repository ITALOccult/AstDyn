#pragma once
/// Fixed values of the Minor Planet Center requests and answers.

#include <cstddef>

namespace astdyn::io::mpc_response {

inline constexpr const char* RECORDS_FORMAT = "OBS80";
inline constexpr const char* OBSERVATORIES_FORMAT = "ObsCodes.html";
/// In the error message of a designation that the MPC cannot identify.
inline constexpr const char* UNKNOWN_TARGET_TEXT = "designation identifier";

/// The list had 2745 stations in December 2026: far fewer lines mean a
/// truncated answer, and so does the absence of these codes.
inline constexpr std::size_t MIN_OBSERVATORIES = 2000;
inline constexpr const char* KNOWN_OBSERVATORIES[] = {"500", "691", "F51",
                                                      "G96"};

}  // namespace astdyn::io::mpc_response

#pragma once
/// Fixed values of the Minor Planet Center requests and answers.

#include <cstddef>

namespace astdyn::io::mpc_response {

inline constexpr const char* RECORDS_FORMAT = "OBS80";
/// The same observations as ADES fields, with the uncertainties the 80-column
/// records cannot carry (rmsra of alpha*cos(delta), rmsdec, arcseconds).
inline constexpr const char* ADES_FORMAT = "ADES_DF";
inline constexpr const char* OBSERVATORIES_FORMAT = "ObsCodes.html";
/// Year, month, day, hour, minute and second of an ADES time.
inline constexpr int ADES_TIME_FIELDS = 6;

/// In the error message of a designation that the MPC cannot identify.
inline constexpr const char* UNKNOWN_TARGET_TEXT = "designation identifier";

/// The list had 2745 stations in December 2026: far fewer lines mean a
/// truncated answer, and so does the absence of these codes.
inline constexpr std::size_t MIN_OBSERVATORIES = 2000;
inline constexpr const char* KNOWN_OBSERVATORIES[] = {"500", "691", "F51",
                                                      "G96"};

}  // namespace astdyn::io::mpc_response

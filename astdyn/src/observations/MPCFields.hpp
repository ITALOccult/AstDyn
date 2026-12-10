#pragma once
/// Fields of an MPC 80-column observation line.

#include <optional>
#include <string>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations::mpc_fields {

/// "(number)" for numbered objects, else the unpacked provisional
/// designation, else the text itself.
std::string designation(const std::string& packed);

std::string note1(char c);
std::string note2(char c);

std::optional<double> magnitude(const std::string& mag_str);

/// 00001-99999, A0000-Z9999, a0000-z9999; 0 when not a number.
int unpack_number(const std::string& packed);

/// "K14A00A" -> "2014 A00A" (century and year only).
std::string unpack_provisional(const std::string& packed);

/// Every field of the line; throws on unreadable numbers.
OpticalObservation observation(const std::string& line);

}  // namespace astdyn::observations::mpc_fields

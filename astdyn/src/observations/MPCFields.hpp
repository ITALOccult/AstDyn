#pragma once
/// Fields of an MPC 80-column observation line.

#include <optional>
#include <string>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations::mpc_fields {

/// Columns 1-12: "(number)" of a minor planet, "67P" of a numbered comet,
/// else the unpacked provisional designation ("2007 TA418", "C/1995 O1"),
/// else the text itself.
std::string designation(const std::string& columns);

std::optional<double> magnitude(const std::string& mag_str);

/// Every field of the line; throws on unreadable numbers.
OpticalObservation observation(const std::string& line);

}  // namespace astdyn::observations::mpc_fields

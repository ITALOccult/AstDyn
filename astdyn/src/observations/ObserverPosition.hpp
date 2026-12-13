#pragma once
/// Place of an observer without a fixed station: spacecraft and roving
/// observers, given by the second record of the observation.

#include <array>
#include <optional>
#include <string>

#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations::observer_position {

using Position = math::Vector3<core::GCRF, physics::Distance>;
/// X, Y and Z as written in the record.
using Coordinates = std::array<double, 3>;

/// Spacecraft position from its three coordinates, in km or, with unit flag
/// '2', in AU (geocentric, equatorial J2000).
Position spacecraft(const Coordinates& coordinates, char unit_flag);

/// Site from "longitude latitude altitude" (degrees East, degrees, metres) at
/// @p time; nothing when the text is unreadable.
std::optional<Position> roving(const std::string& site, time::EpochUTC time);

/// Position in the second record of an MPC 80-column observation.
std::optional<Position> in_mpc_record(const std::string& line,
                                      time::EpochUTC time);

}  // namespace astdyn::observations::observer_position

#pragma once
/// Second line of the .rwo observations made from a spacecraft or by a roving
/// observer: it gives the place of the observer.

#include <optional>
#include <string>

#include "ObserverPosition.hpp"

namespace astdyn::observations::rwo_observer {

/// First line of a satellite observation ('S' record, technology 'S').
bool is_satellite_line(const std::string& line);

/// The line holds the observer's place, not an observation.
bool is_observer_line(const std::string& line);

/// The station code of this record has no coordinates: the next line gives
/// the observer's place.
bool is_needed_by(const std::string& line);

/// Place given by an observer line; nothing when it is unreadable.
std::optional<observer_position::Position> position(const std::string& line,
                                                    time::EpochUTC time);

}  // namespace astdyn::observations::rwo_observer

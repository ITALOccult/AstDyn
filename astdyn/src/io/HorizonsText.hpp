#pragma once
/// Values read from the text of a Horizons API answer.

#include <expected>
#include <string>

#include "astdyn/core/physics_state.hpp"
#include "astdyn/io/HorizonsClient.hpp"

namespace astdyn::io::horizons {

/// RA, Dec [rad] and distance [AU] of the first OBSERVER row.
struct ObserverValues {
    double ra_rad;
    double dec_rad;
    double delta_au;
};

/// The "result" text of the JSON answer; throws when it is not JSON.
std::string result_text(const std::string& raw);

/// The text from $$SOE on; TargetNotFound without it.
std::expected<std::string, HorizonsError> soe_block(
    const std::string& result);

/// Number after token in text, e.g. "EC=".
std::expected<double, HorizonsError> token_value(const std::string& text,
                                                 const std::string& token);

/// A, EC, IN, OM, W, MA of an ELEMENTS block.
std::expected<physics::TraditionalElements, HorizonsError> elements_in(
    const std::string& block);

/// X..VZ of a VECTORS block, in SI.
std::expected<physics::CartesianComponentsSi, HorizonsError> vectors_in(
    const std::string& block);

/// First row of an OBSERVER table; throws on unreadable numbers.
std::expected<ObserverValues, HorizonsError> observer_values(
    const std::string& result);

/// Designation, H and diameter from the object data of the answer.
PhysicalProperties physical_properties(const std::string& result);

}  // namespace astdyn::io::horizons

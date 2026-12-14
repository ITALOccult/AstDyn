#pragma once
/// Requests to the Minor Planet Center services and what their answers hold.
/// Nothing here touches the network.

#include <cstddef>
#include <expected>
#include <string>
#include <vector>

#include "astdyn/io/MPCClient.hpp"
#include "astdyn/observations/ReportedUncertainties.hpp"

namespace astdyn::io::mpc_response {

/// JSON request for the 80-column records of @p target.
std::string observations_request(const std::string& target);

/// JSON request for the whole observatory list in the ObsCodes.html layout.
std::string observatories_request();

/// 80-column records in the answer of the observations service.
std::expected<std::string, MPCError> records_in(const std::string& answer);

/// The uncertainties that observers reported in ADES, for the observations
/// that have both rmsRA and rmsDec. An answer without ADES fields gives none.
std::vector<observations::ReportedUncertainty> uncertainties_in(
    const std::string& answer);

/// The records made at @p since or later. The second record of a satellite or
/// roving observation follows the first one.
std::string records_since(const std::string& records, time::EpochUTC since);

/// Number of stations when @p list looks like the whole observatory list
/// (enough lines, well-known codes present), else ParsingError.
std::expected<std::size_t, MPCError> observatory_count(const std::string& list);

}  // namespace astdyn::io::mpc_response

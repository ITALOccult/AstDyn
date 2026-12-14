#include "MPCResponse.hpp"

#include <algorithm>
#include <nlohmann/json.hpp>
#include <set>
#include <sstream>

#include "../observations/ObservationReaderConstants.hpp"
#include "../observations/ObservationText.hpp"
#include "MPCResponseConstants.hpp"
#include "astdyn/observations/ObservatoryConstants.hpp"

namespace astdyn::io::mpc_response {

namespace {

using nlohmann::json;
namespace reader = observations::reader;

/// The service answers {"error": ..., "message": ...} when it fails.
MPCError error_in(const json& answer) {
    const std::string message =
        answer.is_object() ? answer.value("message", "") : "";
    return message.find(UNKNOWN_TARGET_TEXT) != std::string::npos
               ? MPCError::TargetNotFound
               : MPCError::ParsingError;
}

bool is_second_record(const std::string& line) {
    const std::string notes = reader::MPC_SECOND_RECORD_NOTES;
    return notes.find(line[reader::MPC_NOTE2_COLUMN]) != std::string::npos;
}

bool is_made_since(const std::string& line, time::EpochUTC since) {
    const auto date = observations::text::read_calendar_day(
        line.substr(mpc80::DATE.start, mpc80::DATE.width));
    return observations::text::utc_of(date).mjd() >= since.mjd();
}

}  // namespace

std::string observations_request(const std::string& target) {
    return json{{"desigs", {target}},
                {"output_format", {RECORDS_FORMAT, ADES_FORMAT}}}
        .dump();
}

std::string observatories_request() {
    return json{{"format", OBSERVATORIES_FORMAT}}.dump();
}

std::expected<std::string, MPCError> records_in(const std::string& answer) {
    const json parsed = json::parse(answer, nullptr, false);
    if (!parsed.is_array()) return std::unexpected(error_in(parsed));
    if (parsed.empty() || !parsed[0].is_object())
        return std::unexpected(MPCError::ParsingError);
    const auto records = parsed[0].find(RECORDS_FORMAT);
    if (records == parsed[0].end() || !records->is_string())
        return std::unexpected(MPCError::ParsingError);
    return records->get<std::string>();
}

std::string records_since(const std::string& records, time::EpochUTC since) {
    std::istringstream in(records);
    std::string kept;
    bool is_kept = false;
    for (std::string line; std::getline(in, line);) {
        if (line.size() < mpc80::LINE_LENGTH) continue;
        if (!is_second_record(line)) is_kept = is_made_since(line, since);
        if (is_kept) kept += line + "\n";
    }
    return kept;
}

std::expected<std::size_t, MPCError> observatory_count(
    const std::string& list) {
    std::istringstream in(list);
    std::set<std::string> codes;
    for (std::string line; std::getline(in, line);)
        if (line.size() >= observations::obscodes::MIN_LINE_LENGTH)
            codes.insert(line.substr(0, observations::obscodes::CODE_LENGTH));
    const bool has_known_codes = std::all_of(
        std::begin(KNOWN_OBSERVATORIES), std::end(KNOWN_OBSERVATORIES),
        [&](const char* code) { return codes.contains(code); });
    if (codes.size() < MIN_OBSERVATORIES || !has_known_codes)
        return std::unexpected(MPCError::ParsingError);
    return codes.size();
}

}  // namespace astdyn::io::mpc_response

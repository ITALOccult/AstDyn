/**
 * @file MPCResponseAdes.cpp
 * @brief The ADES fields of the observations service: what the 80-column
 *        records cannot carry, the uncertainties reported by the observers.
 */
#include <cstdio>
#include <nlohmann/json.hpp>

#include "MPCResponse.hpp"
#include "MPCResponseConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::io::mpc_response {

namespace {

using nlohmann::json;

/// The fields of an ADES time.
struct AdesTime {
    int year = 0, month = 0, day = 0, hour = 0, minute = 0;
    double second = 0.0;
};

/// MJD UTC of an ADES time, "2025-07-20T08:10:13.9Z".
std::optional<double> mjd_of_ades_time(const std::string& text) {
    AdesTime t;
    const int fields =
        std::sscanf(text.c_str(), "%d-%d-%dT%d:%d:%lf", &t.year, &t.month,
                    &t.day, &t.hour, &t.minute, &t.second);
    if (fields != ADES_TIME_FIELDS) return std::nullopt;
    const double seconds_of_day = t.hour * constants::SECONDS_PER_HOUR +
                                  t.minute * constants::SECONDS_PER_MINUTE +
                                  t.second;
    return time::calendar_to_mjd(t.year, t.month, t.day,
                                 seconds_of_day / constants::SECONDS_PER_DAY);
}

/// An ADES field that the service sends as a string, or null.
std::optional<double> number_in(const json& row, const char* key) {
    const auto field = row.find(key);
    if (field == row.end() || !field->is_string()) return std::nullopt;
    try {
        return std::stod(field->get<std::string>());
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

std::optional<observations::ReportedUncertainty> uncertainty_of(
    const json& row) {
    if (!row.is_object()) return std::nullopt;
    const auto rms_ra = number_in(row, "rmsra");
    const auto rms_dec = number_in(row, "rmsdec");
    const auto time = row.value("obstime", json()).is_string()
                          ? mjd_of_ades_time(row["obstime"])
                          : std::nullopt;
    if (!rms_ra || !rms_dec || !time || !row.value("stn", json()).is_string())
        return std::nullopt;
    return observations::ReportedUncertainty{*time, row["stn"], *rms_ra,
                                             *rms_dec};
}

/// The ADES rows of the answer; none when it has no ADES fields.
json ades_rows_in(const json& answer) {
    if (!answer.is_array() || answer.empty() || !answer[0].is_object())
        return json::array();
    const json rows = answer[0].value(ADES_FORMAT, json::array());
    return rows.is_array() ? rows : json::array();
}

}  // namespace

std::vector<observations::ReportedUncertainty> uncertainties_in(
    const std::string& answer) {
    const json rows = ades_rows_in(json::parse(answer, nullptr, false));
    std::vector<observations::ReportedUncertainty> uncertainties;
    for (const auto& row : rows)
        if (const auto report = uncertainty_of(row))
            uncertainties.push_back(*report);
    return uncertainties;
}

}  // namespace astdyn::io::mpc_response

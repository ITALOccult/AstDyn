/// The occultation event that station_planner reads.

#include <fstream>
#include <stdexcept>

#include "astdyn/time/TimeScale.hpp"
#include "station_planner_parts.hpp"

namespace station_planner {

namespace {

Eigen::Vector2d pair_of(const json& elements, const std::string& suffix) {
    // The keys are x, dx, d2x, d3x and the same with y.
    return {elements.at(suffix + "x").get<double>(),
            elements.at(suffix + "y").get<double>()};
}

}  // namespace

json read_event(const Arguments& arguments) {
    std::ifstream in(arguments.files.events);
    if (!in) throw std::runtime_error("cannot open " + arguments.files.events);
    const json root = json::parse(in);
    const auto& events = root.at("events");
    const int index = arguments.event_index;
    if (index < 0 || index >= static_cast<int>(events.size()))
        throw std::runtime_error("event index out of range");
    return events.at(static_cast<std::size_t>(index));
}

BesselianElements elements_of(const json& event) {
    const auto& when = event.at("event");
    const auto& star = event.at("star");
    const auto& elements = event.at("elements");
    const double mjd = astdyn::time::calendar_to_mjd(
        when.at("year").get<int>(), when.at("month").get<int>(),
        when.at("day").get<int>(),
        when.at("ut_closest_h").get<double>() / HOURS_PER_DAY);
    return {astdyn::time::EpochUTC::from_mjd(mjd),
            {pair_of(elements, ""), pair_of(elements, "d"),
             pair_of(elements, "d2"), pair_of(elements, "d3")},
            astdyn::astrometry::Angle::from_deg(
                star.at("app_ra_h").get<double>() * HOURS_TO_DEG),
            astdyn::astrometry::Angle::from_deg(
                star.at("app_dec_deg").get<double>())};
}

}  // namespace station_planner

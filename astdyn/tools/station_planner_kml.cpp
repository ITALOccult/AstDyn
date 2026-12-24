/// The lines of the stations for Google Earth.

#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "station_planner_parts.hpp"

namespace station_planner {

namespace {

void write_line(std::ostream& out, const Report& report, double offset_km) {
    const double height_m = report.arguments.ground.height_m;
    out << "<LineString><tessellate>1</tessellate><coordinates>";
    for (double hours = -KML_HALF_WINDOW_H; hours <= KML_HALF_WINDOW_H;
         hours += KML_STEP_H) {
        const auto site =
            report.track.ground_point({offset_km, height_m}, hours);
        if (site)
            out << site->longitude.to_deg() << "," << site->latitude.to_deg()
                << ",0 ";
    }
    out << "</coordinates></LineString>";
}

void write_station_line(std::ostream& out, const Report& report,
                        std::size_t index) {
    const double offset_km = report.result.mobile[index].cross_track_km;
    out << "<Placemark><name>Station " << index + 1 << " ("
        << std::setprecision(DISTANCE_DIGITS) << std::showpos << offset_km
        << std::noshowpos << " km)</name>" << std::setprecision(KML_DIGITS);
    write_line(out, report, offset_km);
    out << "</Placemark>\n";
}

std::string escaped(const std::string& text) {
    std::string safe;
    for (const char c : text) {
        if (c == '&')
            safe += "&amp;";
        else if (c == '<')
            safe += "&lt;";
        else
            safe += c;
    }
    return safe;
}

void write_site(std::ostream& out, const FixedSite& fixed) {
    out << "<Placemark><name>" << escaped(fixed.name)
        << "</name><Point><coordinates>" << fixed.site.longitude.to_deg() << ","
        << fixed.site.latitude.to_deg()
        << ",0</coordinates></Point></Placemark>\n";
}

}  // namespace

void write_kml(const Report& report, const std::string& path) {
    std::ofstream out(path);
    out << std::fixed << std::setprecision(KML_DIGITS)
        << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
           "<kml xmlns=\"http://www.opengis.net/kml/2.2\"><Document>\n"
           "<name>Observing stations</name>\n"
           "<Placemark><name>Central line</name>";
    write_line(out, report, 0.0);
    out << "</Placemark>\n";
    for (std::size_t i = 0; i < report.result.mobile.size(); ++i)
        write_station_line(out, report, i);
    for (const auto& fixed : report.problem.sites) write_site(out, fixed);
    out << "</Document></kml>\n";
    if (!out.flush()) throw std::runtime_error("cannot write " + path);
}

}  // namespace station_planner

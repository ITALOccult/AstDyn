/**
 * @file OccultationXMLIO.cpp
 * @brief Reader/writer for Occult4's "occelmnt" XML format.
 *
 * Field order follows Occult4's published specification; see
 * OccultationEvent.hpp and OccultationXMLLayout.hpp.
 */
#include "astdyn/io/OccultationXMLIO.hpp"

#include "OccultationXMLFields.hpp"
#include "OccultationXMLLayout.hpp"
#include "OccultationXMLLines.hpp"

#include <fstream>
#include <sstream>

namespace astdyn::io {

OccultationEvent OccultationXMLIO::parse_event_node(const std::string& xml) {
    OccultationEvent event;
    for (const auto& section : occelmnt::EVENT_SECTIONS)
        occelmnt::read_section(xml, section, event);
    event.err_path_widths =
        occelmnt::path_widths_from_record(event.err_path_widths);
    return event;
}

std::string OccultationXMLIO::format_event_node(const OccultationEvent& ev) {
    using namespace occelmnt;
    return "  <Event>" + std::string(EOL) + elements_line(ev) + earth_line(ev) +
           star_line(ev) + object_line(ev) + orbit_line(ev) + errors_line(ev) +
           star_quality_line(ev) + id_line(ev) + "  </Event>" + EOL;
}

std::vector<OccultationEvent> OccultationXMLIO::read_string(
    const std::string& xml) {
    std::vector<OccultationEvent> events;
    size_t pos = 0;
    const std::string open = "<Event>", close = "</Event>";
    while ((pos = xml.find(open, pos)) != std::string::npos) {
        const auto end = xml.find(close, pos);
        if (end == std::string::npos) break;
        events.push_back(
            parse_event_node(xml.substr(pos, end - pos + close.size())));
        pos = end + close.size();
    }
    return events;
}

std::vector<OccultationEvent> OccultationXMLIO::read_file(
    const std::string& filename) {
    std::ifstream in(filename);
    if (!in) return {};
    std::stringstream buf;
    buf << in.rdbuf();
    return read_string(buf.str());
}

std::string OccultationXMLIO::write_string(
    const std::vector<OccultationEvent>& events) {
    std::stringstream ss;
    // No XML declaration: Occult4 and OccultWatcher reject the file when one is
    // present ("The file is not occelmnt XML file"), and Occult4's own output
    // starts straight at <Occultations>.
    ss << "<Occultations>" << occelmnt::EOL;
    for (const auto& ev : events) ss << format_event_node(ev);
    ss << "</Occultations>" << occelmnt::EOL;
    return ss.str();
}

bool OccultationXMLIO::write_file(const std::vector<OccultationEvent>& events,
                                  const std::string& filename) {
    // Binary: the CRLF of OccultWatcher is written explicitly, text mode on
    // Windows would turn it into CR CR LF.
    std::ofstream out(filename, std::ios::binary);
    if (!out) return false;
    out << write_string(events);
    return out.good();
}

}  // namespace astdyn::io

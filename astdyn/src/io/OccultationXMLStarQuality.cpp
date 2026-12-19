/**
 * @file OccultationXMLStarQuality.cpp
 * @brief The <StarQuality> line of an occelmnt <Event>: ioccultcalc's own.
 */
#include "OccultationXMLLines.hpp"

#include "OccultationXMLLayout.hpp"

namespace astdyn::io::occelmnt {

std::string star_quality_line(const OccultationEvent& event) {
    if (event.star_quality.empty()) return "";
    std::string line = "    <StarQuality>" + event.star_quality;
    for (const auto& reason : event.star_quality_reasons) line += "," + reason;
    return line + "</StarQuality>" + EOL;
}

}  // namespace astdyn::io::occelmnt

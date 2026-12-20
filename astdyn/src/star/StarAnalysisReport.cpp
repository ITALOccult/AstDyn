#include "astdyn/star/StarAnalysisReport.hpp"

#include "StarAnalysisJson.hpp"
#include "astdyn/star/StarAnalysisConstants.hpp"

#include <iomanip>
#include <sstream>

namespace astdyn::star {
namespace {

using report::json;

/// The fixed indentation step of the XML.
const std::string XML_INDENT = "  ";

std::string escaped(const std::string& text) {
    std::string out;
    for (const char c : text) {
        if (c == '&') out += "&amp;";
        else if (c == '<') out += "&lt;";
        else if (c == '>') out += "&gt;";
        else out += c;
    }
    return out;
}

std::string scalar_text(const json& value) {
    if (value.is_string()) return escaped(value.get<std::string>());
    if (value.is_null()) return "";
    return value.dump();
}

void write_element(std::ostream& out, const std::string& name,
                   const json& value, const std::string& indent);

/// An array becomes repeated <item> elements, an object nested elements.
void write_children(std::ostream& out, const json& value,
                    const std::string& indent) {
    if (value.is_array()) {
        for (const auto& item : value)
            write_element(out, "item", item, indent);
        return;
    }
    for (const auto& [key, item] : value.items())
        write_element(out, key, item, indent);
}

void write_element(std::ostream& out, const std::string& name,
                   const json& value, const std::string& indent) {
    out << indent << "<" << name << ">";
    if (value.is_structured()) {
        out << "\n";
        write_children(out, value, indent + XML_INDENT);
        out << indent;
    } else {
        out << scalar_text(value);
    }
    out << "</" << name << ">\n";
}

json stars_json(const AnalysisReport& report) {
    json stars = json::array();
    for (const auto& analysis : report.analyses)
        stars.push_back(report::analysis_json(analysis));
    return stars;
}

void write_star_text(std::ostream& out, const StarAnalysis& analysis) {
    const auto& place = analysis.position.final_place;
    out << "Gaia DR3 " << analysis.identity.source_id << " ("
        << analysis.identity.origin << ")\n"
        << std::fixed << std::setprecision(TEXT_DEGREE_DIGITS) << "  place  RA "
        << place.ra_deg << " deg  Dec " << place.dec_deg << " deg\n";
    for (const auto& c : analysis.position.corrections)
        out << std::setprecision(TEXT_MAS_DIGITS) << "  " << c.name << ": "
            << c.d_ra_cosdec_mas << ", " << c.d_dec_mas << " mas"
            << (c.is_applied ? "" : " (not applied)") << "\n";
    out << "  diameter " << analysis.diameter.value_mas << " mas ("
        << analysis.diameter.method << ")\n  quality "
        << name_of(analysis.quality.verdict) << "\n";
    for (const auto& reason : analysis.quality.reasons)
        out << "    " << reason << "\n";
}

}  // namespace

std::string report_json(const AnalysisReport& report) {
    const json root = {{"options", report::options_json(report.options)},
                       {"stars", stars_json(report)}};
    return root.dump(2);
}

std::string report_xml(const AnalysisReport& report) {
    std::ostringstream out;
    out << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<StarAnalyses>\n";
    write_element(out, "options", report::options_json(report.options),
                  XML_INDENT);
    for (const auto& analysis : report.analyses)
        write_element(out, "StarAnalysis", report::analysis_json(analysis),
                      XML_INDENT);
    out << "</StarAnalyses>\n";
    return out.str();
}

std::string report_text(const AnalysisReport& report) {
    std::ostringstream out;
    for (const auto& analysis : report.analyses)
        write_star_text(out, analysis);
    return out.str();
}

}  // namespace astdyn::star

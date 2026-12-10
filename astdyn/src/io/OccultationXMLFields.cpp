/**
 * @file OccultationXMLFields.cpp
 * @brief Reading the comma-separated fields of an occelmnt <Event>.
 */
#include "OccultationXMLFields.hpp"

#include <sstream>
#include <stdexcept>

namespace astdyn::io::occelmnt {
namespace {

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    const auto last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

/// @p text as a number, or @p fallback when empty or unparsable.
double number_or(const std::string& text, double fallback) {
    if (text.empty()) return fallback;
    try {
        return std::stod(text);
    } catch (const std::logic_error&) {
        return fallback;
    }
}

int integer_or(const std::string& text, int fallback) {
    if (text.empty()) return fallback;
    try {
        return std::stoi(text);
    } catch (const std::logic_error&) {
        return fallback;
    }
}

/// Assigns one field's text to the event member it belongs to.
struct FieldAssignment {
    const std::string& text;
    double fallback;
    OccultationEvent& event;

    void operator()(double OccultationEvent::*member) const {
        event.*member = number_or(text, fallback);
    }

    void operator()(int OccultationEvent::*member) const {
        event.*member = integer_or(text, static_cast<int>(fallback));
    }

    void operator()(std::string OccultationEvent::*member) const {
        event.*member = text;
    }

    /// Occult4 writes the JWST flag as True/False; the spec also allows 1/0.
    void operator()(bool OccultationEvent::*member) const {
        event.*member = text == "True" || text == "true" || text == "1";
    }
};

}  // namespace

std::string extract_tag(const std::string& source, const std::string& tag) {
    const std::string open = "<" + tag + ">";
    const std::string close = "</" + tag + ">";
    const auto start = source.find(open);
    if (start == std::string::npos) return {};
    const auto end = source.find(close, start);
    if (end == std::string::npos) return {};
    return source.substr(start + open.size(), end - start - open.size());
}

std::vector<std::string> split_fields(const std::string& csv) {
    std::vector<std::string> fields;
    std::stringstream stream(csv);
    std::string item;
    while (std::getline(stream, item, ',')) fields.push_back(trimmed(item));
    return fields;
}

void read_section(const std::string& event_xml, const SectionSpec& section,
                  OccultationEvent& event) {
    const auto values = split_fields(extract_tag(event_xml, section.tag));
    std::size_t index = 0;
    for (const auto& field : section.fields) {
        const std::string text =
            index < values.size() ? values[index] : std::string{};
        std::visit(FieldAssignment{text, field.fallback, event}, field.member);
        ++index;
    }
}

double path_widths_record(double path_widths) {
    return path_widths > 0.0 ? path_widths + PATH_WIDTH_OFFSET : 0.0;
}

double path_widths_from_record(double record) {
    return record > 0.0 ? record - PATH_WIDTH_OFFSET : 0.0;
}

}  // namespace astdyn::io::occelmnt

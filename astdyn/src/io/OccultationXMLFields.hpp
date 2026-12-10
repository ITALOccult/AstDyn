/**
 * @file OccultationXMLFields.hpp
 * @brief Reading the comma-separated fields of an occelmnt <Event>.
 */
#ifndef ASTDYN_IO_OCCULTATION_XML_FIELDS_HPP
#define ASTDYN_IO_OCCULTATION_XML_FIELDS_HPP

#include "OccultationXMLLayout.hpp"

#include <string>
#include <vector>

namespace astdyn::io::occelmnt {

/// Value of <tag>...</tag> within @p source, or an empty string when absent.
std::string extract_tag(const std::string& source, const std::string& tag);

/// Fields are comma-separated and may legitimately be empty (the K2 flag).
std::vector<std::string> split_fields(const std::string& csv);

/// Reads the fields of @p section found in @p event_xml into @p event.
void read_section(const std::string& event_xml, const SectionSpec& section,
                  OccultationEvent& event);

/// Path-width error as stored in <Errors>, offset by PATH_WIDTH_OFFSET.
double path_widths_record(double path_widths);

/// Path-width error from its <Errors> record.
double path_widths_from_record(double record);

}  // namespace astdyn::io::occelmnt

#endif  // ASTDYN_IO_OCCULTATION_XML_FIELDS_HPP

/**
 * @file IauJsonText.hpp
 * @brief Minimal reading of the IAU star-names JSON file.
 */
#ifndef IOC_GAIA_IAU_JSON_TEXT_HPP
#define IOC_GAIA_IAU_JSON_TEXT_HPP

#include <istream>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace ioc::gaia::iau_parsing {

/// "key": "value" pairs of one JSON object.
using Fields = std::unordered_map<std::string, std::string>;

/// The text between the first '[' and the last ']' of the file.
std::optional<std::string> json_array_text(std::istream& file);

/// The top-level objects of the text of a JSON array.
std::vector<std::string> json_objects(const std::string& array_text);

/// The string-valued fields of one JSON object.
Fields json_fields(const std::string& json_star);

}  // namespace ioc::gaia::iau_parsing

#endif  // IOC_GAIA_IAU_JSON_TEXT_HPP

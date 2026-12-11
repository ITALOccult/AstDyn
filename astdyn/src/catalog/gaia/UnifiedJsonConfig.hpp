#pragma once
/// The flat JSON object of a UnifiedGaiaCatalog configuration.

#include <map>
#include <string>

namespace ioc::gaia::unified {

/// Key/value pairs of a one-level JSON object. Blanks outside quotes are
/// dropped, pairs are split at commas and keys at the first colon; values
/// keep their text (no nesting, no escapes).
std::map<std::string, std::string> flat_json_fields(const std::string& json);

}  // namespace ioc::gaia::unified

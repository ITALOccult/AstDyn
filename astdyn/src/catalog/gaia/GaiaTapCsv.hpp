#pragma once
/// Stars from the CSV answer of the Gaia archive.

#include <astdyn/catalog/gaia/types.h>

#include <string>
#include <vector>

namespace ioc::gaia::tap {

/// Valid stars of a CSV answer whose columns follow BASIC_COLUMNS and then
/// ERROR_MODEL_COLUMNS. The header line, blank lines and '#' comments are
/// skipped; a field that is missing or not a number keeps its default.
std::vector<GaiaStar> stars_from_csv(const std::string& csv_text);

/// Whether the whole table arrived: every line of the archive, the last one
/// too, ends with a newline. A cut one would pass for shorter numbers.
[[nodiscard]] bool is_complete_csv(const std::string& csv_text);

}  // namespace ioc::gaia::tap

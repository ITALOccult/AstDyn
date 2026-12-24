#pragma once
/// The "shape" block of the native JSON.

#include "astdyn/shape/ShapeReport.hpp"

#include <nlohmann/json.hpp>

namespace astdyn::io {

[[nodiscard]] nlohmann::json shape_json(const shape::ShapeReport& report);

}  // namespace astdyn::io

#pragma once
/// Checks shared by the DAMIT readers.

#include "astdyn/shape/ShapeModel.hpp"

#include <stdexcept>
#include <string>

namespace astdyn::shape {

/// The error of a file that is not what it should be.
[[nodiscard]] std::runtime_error malformed(const std::string& source_name,
                                           const std::string& reason);

/// @p mesh itself, once it is known to describe a surface.
[[nodiscard]] Mesh checked(Mesh mesh, const std::string& source_name);

}  // namespace astdyn::shape

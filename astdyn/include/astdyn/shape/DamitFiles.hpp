#pragma once
/**
 * @file DamitFiles.hpp
 * @brief Readers of the DAMIT files spin.txt, shape.obj and shape.txt.
 *
 * Every reader throws std::runtime_error, naming the source, when the file
 * is not what it should be: a truncated mesh must not become a silhouette.
 */

#include "astdyn/shape/ShapeModel.hpp"

#include <istream>
#include <string>

namespace astdyn::shape {

/// spin.txt: pole and period on the first line, epoch and phase on the
/// second. The YORP term is not in the file (see DamitTables.hpp).
[[nodiscard]] SpinState read_spin(std::istream& input,
                                  const std::string& source_name);

/// shape.obj: Wavefront "v x y z" and "f a b c" records.
[[nodiscard]] Mesh read_shape_obj(std::istream& input,
                                  const std::string& source_name);

/// shape.txt: vertex and face counts, the vertices, then the faces, each
/// with or without its leading vertex count (3).
[[nodiscard]] Mesh read_shape_txt(std::istream& input,
                                  const std::string& source_name);

}  // namespace astdyn::shape

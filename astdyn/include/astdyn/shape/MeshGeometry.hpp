#pragma once
/// Volume, centre and mean size of a mesh.

#include "astdyn/shape/ShapeModel.hpp"

namespace astdyn::shape {

/// Enclosed volume; negative when the faces are wound inwards.
[[nodiscard]] double signed_volume(const Mesh& mesh);

/// Centre of mass at uniform density, in the body frame.
[[nodiscard]] Eigen::Vector3d uniform_density_centre(const Mesh& mesh);

/// Diameter of the disc whose area is the mean, over all directions, of the
/// projected area. It is what radiometric diameters measure; for a convex
/// body the mean projected area is a quarter of the surface (Cauchy).
[[nodiscard]] double mean_projected_diameter(const Mesh& mesh);

}  // namespace astdyn::shape

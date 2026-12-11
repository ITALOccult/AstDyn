#pragma once
/// SVG drawings of shadow paths: local maps and the global world map.

#include "astdyn/astrometry/OccultationMapper.hpp"

#include <memory>
#include <ostream>
#include <string>

namespace astdyn::astrometry::map_svg {

/// Single path on a dark local map centred on its middle point.
void write_path_svg(const OccultationPath& path, const std::string& filename);

/// Two paths with their shadows, centred on the second one.
void write_comparison_svg(const OccultationPath& first,
                          const OccultationPath& second,
                          const std::string& filename);

}  // namespace astdyn::astrometry::map_svg

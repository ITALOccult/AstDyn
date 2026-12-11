#pragma once
/// KML files of shadow paths for Google Earth.

#include "astdyn/astrometry/OccultationMapper.hpp"

#include <string>
#include <vector>

namespace astdyn::astrometry::map_kml {

/// Centre line, shadow limits and area, 1-sigma limits and zone.
void write_path_kml(const OccultationPath& path, const std::string& filename);

/// One folder per path with its centre line and shadow area; false when
/// the file could not be written.
bool write_system_kml(const std::vector<OccultationPath>& paths,
                      const std::vector<std::string>& labels,
                      const std::string& filename);

}  // namespace astdyn::astrometry::map_kml

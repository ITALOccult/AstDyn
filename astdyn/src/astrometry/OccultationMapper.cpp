/**
 * @file OccultationMapper.cpp
 */

#include "astdyn/astrometry/OccultationMapper.hpp"

#include "OccultationGlobalSvg.hpp"
#include "OccultationMapGeometry.hpp"
#include "OccultationMapKml.hpp"
#include "OccultationMapSvg.hpp"
#include "OccultationSunlight.hpp"

namespace astdyn::astrometry {

OccultationPath OccultationMapper::compute_path(
    const OccultationParameters& params, const PathRequest& request) {
    return map_geometry::traced_path(params, request);
}

void OccultationMapper::export_svg(const OccultationPath& path,
                                   const std::string& filename) {
    map_svg::write_path_svg(path, filename);
}

void OccultationMapper::export_comparison_svg(const OccultationPath& first,
                                              const OccultationPath& second,
                                              const std::string& filename) {
    map_svg::write_comparison_svg(first, second, filename);
}

bool OccultationMapper::export_global_svg(
    const MapLayers& layers, const std::string& filename,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
    const GlobalMapView& view) {
    return global_svg::write_global_svg(layers, filename, ephem, view);
}

void OccultationMapper::export_kml(const OccultationPath& path,
                                   const std::string& filename) {
    map_kml::write_path_kml(path, filename);
}

bool OccultationMapper::export_kml(const std::vector<OccultationPath>& paths,
                                   const std::vector<std::string>& labels,
                                   const std::string& filename) {
    return map_kml::write_system_kml(paths, labels, filename);
}

PathVisibility OccultationMapper::assess_visibility(
    const OccultationParameters& params, const SkyDirection& star,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
    const VisibilityLimits& limits) {
    return sunlight::darkest_visible_point(params, star, ephem, limits);
}

}  // namespace astdyn::astrometry

#pragma once
/// Pieces of the global SVG map: world background, tracks and legend.

#include "astdyn/astrometry/OccultationMapper.hpp"

#include <memory>
#include <ostream>
#include <string>
#include <vector>

namespace astdyn::astrometry::global_svg {

/// Output stream and zoom: line widths and fonts scale as 1/zoom.
struct Canvas {
    std::ostream& out;
    double zoom;
};

/// Visible window of the map, SVG units.
struct ViewBox {
    double x;
    double y;
    double width;
    double height;
};

/// Colour of path @p index, or @p fallback past the given colours.
std::string color_of(const MapLayers& layers, size_t index,
                     const std::string& fallback);

/// SVG x and y of a point: 10 units per degree, north up.
double lon_to_svg(double lon_deg);
double lat_to_svg(double lat_deg);
std::string svg_xy(const GeoPoint& point);

/// Window around the view centre, kept inside the map near the poles.
ViewBox view_box_of(const GlobalMapView& view);

/// Opening tag and the filters and gradients of the paths.
void write_header(const Canvas& canvas, const ViewBox& box,
                  const MapLayers& layers);

/// Sea, graticule, coastlines, borders and cities.
void write_world(const Canvas& canvas);

/// Day/night terminator, split where it jumps across the map.
void write_terminator(const Canvas& canvas,
                      const std::vector<GeoPoint>& points);

/// Uncertainty band, shadow, limits, centre line and time markers.
void write_track(const Canvas& canvas, const MapLayers& layers,
                 size_t index);

/// Title box and one legend row per path.
void write_legend(const Canvas& canvas, const ViewBox& box,
                  const MapLayers& layers);

/// The whole map; false when the file could not be written.
bool write_global_svg(
    const MapLayers& layers, const std::string& filename,
    const std::shared_ptr<ephemeris::PlanetaryEphemeris>& ephem,
    const GlobalMapView& view);

}  // namespace astdyn::astrometry::global_svg

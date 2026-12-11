#include "OccultationGlobalSvg.hpp"

#include "OccultationMapperConstants.hpp"
#include "OccultationSunlight.hpp"

#include <algorithm>
#include <fstream>
#include <sstream>

namespace astdyn::astrometry::global_svg {

namespace {

void write_defs(const Canvas& canvas, const MapLayers& layers) {
    auto& out = canvas.out;
    out << "  <defs>\n";
    out << "    <filter id=\"glow\" x=\"-50%\" y=\"-50%\" width=\"200%\" "
           "height=\"200%\">\n";
    out << "      <feGaussianBlur stdDeviation=\"" << GLOW_BLUR / canvas.zoom
        << "\" result=\"blur\" />\n";
    out << "      <feComposite in=\"SourceGraphic\" in2=\"blur\" "
           "operator=\"over\" />\n";
    out << "    </filter>\n";
    for (size_t i = 0; i < layers.paths.size(); ++i) {
        const std::string color = color_of(layers, i, "#ffffff");
        out << "    <linearGradient id=\"grad" << i
            << "\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"0%\">\n";
        out << "      <stop offset=\"0%\" stop-color=\"" << color
            << "\" stop-opacity=\"0.05\" />\n";
        out << "      <stop offset=\"50%\" stop-color=\"" << color
            << "\" stop-opacity=\"0.2\" />\n";
        out << "      <stop offset=\"100%\" stop-color=\"" << color
            << "\" stop-opacity=\"0.05\" />\n";
        out << "    </linearGradient>\n";
    }
    out << "  </defs>\n";
}

/// Only a single-event map has one instant to draw the terminator for.
std::vector<GeoPoint> terminator_of(
    const MapLayers& layers,
    const std::shared_ptr<ephemeris::PlanetaryEphemeris>& ephem) {
    if (layers.paths.size() != 1 || !layers.paths[0].tca) return {};
    return sunlight::terminator_points(*layers.paths[0].tca, ephem);
}

}  // namespace

std::string color_of(const MapLayers& layers, size_t index,
                     const std::string& fallback) {
    return index < layers.colors.size() ? layers.colors[index] : fallback;
}

double lon_to_svg(double lon_deg) { return lon_deg * UNITS_PER_DEG; }

double lat_to_svg(double lat_deg) { return -lat_deg * UNITS_PER_DEG; }

std::string svg_xy(const GeoPoint& point) {
    std::ostringstream text;
    text << point.lon.to_deg() * UNITS_PER_DEG << ","
         << -point.lat.to_deg() * UNITS_PER_DEG;
    return text.str();
}

ViewBox view_box_of(const GlobalMapView& view) {
    const double width = WORLD_WIDTH / view.zoom;
    const double height = WORLD_HEIGHT / view.zoom;
    // Keep the window inside the map: a track near a pole centred it
    // beyond 90 deg.
    const double half_height_deg = height / HALF_HEIGHT_UNITS_PER_DEG;
    const double lat_deg = std::clamp(view.center_lat.to_deg(),
                                      -POLE_LAT_DEG + half_height_deg,
                                      POLE_LAT_DEG - half_height_deg);
    return {view.center_lon.to_deg() * UNITS_PER_DEG - width / 2.0,
            -lat_deg * UNITS_PER_DEG - height / 2.0, width, height};
}

void write_header(const Canvas& canvas, const ViewBox& box,
                  const MapLayers& layers) {
    canvas.out << "<svg viewBox=\"" << box.x << " " << box.y << " "
               << box.width << " " << box.height
               << "\" xmlns=\"http://www.w3.org/2000/svg\" "
                  "style=\"background-color:#f8fafc; font-family: 'Outfit', "
                  "'Inter', sans-serif;\">\n";
    write_defs(canvas, layers);
}

bool write_global_svg(
    const MapLayers& layers, const std::string& filename,
    const std::shared_ptr<ephemeris::PlanetaryEphemeris>& ephem,
    const GlobalMapView& view) {
    std::ofstream out(filename);
    const Canvas canvas{out, view.zoom};
    const ViewBox box = view_box_of(view);
    write_header(canvas, box, layers);
    write_world(canvas);
    write_terminator(canvas, terminator_of(layers, ephem));
    for (size_t i = 0; i < layers.paths.size(); ++i)
        write_track(canvas, layers, i);
    write_legend(canvas, box, layers);
    out << "</svg>\n";
    out.close();
    return !out.fail();
}

}  // namespace astdyn::astrometry::global_svg

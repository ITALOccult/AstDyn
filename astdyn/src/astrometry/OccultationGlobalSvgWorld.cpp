#include "OccultationGlobalSvg.hpp"

#include "OccultationMapperConstants.hpp"
#include "astdyn/astrometry/WorldMapData.hpp"

namespace astdyn::astrometry::global_svg {

namespace {

void write_graticule(const Canvas& canvas) {
    auto& out = canvas.out;
    out << "  <g stroke=\"#cbd5e1\" stroke-width=\""
        << GRATICULE_WIDTH / canvas.zoom << "\" stroke-dasharray=\""
        << GRATICULE_DASH / canvas.zoom << "," << GRATICULE_GAP / canvas.zoom
        << "\" opacity=\"0.6\">\n";
    for (int lat = -GRATICULE_MAX_LAT_DEG; lat <= GRATICULE_MAX_LAT_DEG;
         lat += GRATICULE_STEP_DEG)
        out << "    <line x1=\"-1800\" y1=\"" << lat_to_svg(lat)
            << "\" x2=\"1800\" y2=\"" << lat_to_svg(lat) << "\" />\n";
    for (int lon = -GRATICULE_MAX_LON_DEG; lon <= GRATICULE_MAX_LON_DEG;
         lon += GRATICULE_STEP_DEG)
        out << "    <line x1=\"" << lon_to_svg(lon) << "\" y1=\"-900\" x2=\""
            << lon_to_svg(lon) << "\" y2=\"900\" />\n";
    out << "  </g>\n";
}

void write_paths(std::ostream& out, const std::vector<std::string>& paths) {
    for (const auto& d : paths) out << "    <path d=\"" << d << "\" />\n";
    out << "  </g>\n";
}

void write_coastlines(const Canvas& canvas) {
    canvas.out << "  <g fill=\"#f1f5f9\" stroke=\"#94a3b8\" stroke-width=\""
               << COAST_WIDTH / canvas.zoom
               << "\" transform=\"scale(10, -10)\">\n";
    write_paths(canvas.out, WorldMapData::get_coastlines());
}

void write_borders(const Canvas& canvas) {
    canvas.out << "  <g fill=\"none\" stroke=\"#94a3b8\" stroke-width=\""
               << BORDER_WIDTH / canvas.zoom << "\" stroke-dasharray=\""
               << BORDER_DASH / canvas.zoom << ","
               << BORDER_DASH / canvas.zoom
               << "\" transform=\"scale(10, -10)\" opacity=\"0.8\">\n";
    write_paths(canvas.out, WorldMapData::get_borders());
}

/// Small dot, and a label with a light halo for readability.
void write_city(const Canvas& canvas, const CityData& city) {
    const double cx = lon_to_svg(city.lon);
    const double cy = lat_to_svg(city.lat);
    const double zoom = canvas.zoom;
    canvas.out << "    <circle cx=\"" << cx << "\" cy=\"" << cy << "\" r=\""
               << CITY_RADIUS / zoom
               << "\" fill=\"#334155\" opacity=\"0.8\" />\n";
    canvas.out << "    <text x=\"" << cx + CITY_LABEL_DX / zoom << "\" y=\""
               << cy + CITY_LABEL_DY / zoom
               << "\" fill=\"#334155\" font-size=\"" << CITY_FONT_SIZE / zoom
               << "\" font-weight=\"600\" opacity=\"0.8\" "
                  "stroke=\"#ffffff\" stroke-width=\""
               << CITY_HALO_WIDTH / zoom << "\" paint-order=\"stroke\">"
               << city.name << "</text>\n";
}

}  // namespace

void write_world(const Canvas& canvas) {
    canvas.out << "  <rect x=\"-1800\" y=\"-900\" width=\"3600\" "
                  "height=\"1800\" fill=\"#f8fafc\" />\n";
    write_graticule(canvas);
    write_coastlines(canvas);
    write_borders(canvas);
    canvas.out << "  <g>\n";
    for (const auto& city : WorldMapData::get_major_cities())
        write_city(canvas, city);
    canvas.out << "  </g>\n";
}

}  // namespace astdyn::astrometry::global_svg

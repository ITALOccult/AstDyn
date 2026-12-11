#include "OccultationGlobalSvg.hpp"

#include "OccultationMapperConstants.hpp"

#include <cmath>

namespace astdyn::astrometry::global_svg {

namespace {

/// Look of one polyline of a track.
struct LineStyle {
    std::string color;
    double width;
    double opacity;
    bool is_dashed;
};

bool longitude_jump(const GeoPoint& a, const GeoPoint& b) {
    return std::abs(a.lon.to_deg() - b.lon.to_deg()) > MAX_LON_STEP_DEG;
}

std::vector<std::vector<GeoPoint>> continuous_segments(
    const std::vector<GeoPoint>& pts) {
    std::vector<std::vector<GeoPoint>> segments;
    for (size_t k = 0; k < pts.size(); ++k) {
        if (k == 0 || longitude_jump(pts[k - 1], pts[k]))
            segments.emplace_back();
        segments.back().push_back(pts[k]);
    }
    return segments;
}

bool straddles_jump(const std::vector<GeoPoint>& north,
                    const std::vector<GeoPoint>& south, size_t k) {
    return longitude_jump(north[k], north[k + 1]) ||
           longitude_jump(south[k], south[k + 1]) ||
           longitude_jump(north[k], south[k]) ||
           longitude_jump(north[k + 1], south[k + 1]);
}

/// Band between two boundaries as quadrilaterals, skipping those that
/// would straddle a longitude jump.
std::string band_path(const std::vector<GeoPoint>& north,
                      const std::vector<GeoPoint>& south) {
    std::string d;
    for (size_t k = 0; k + 1 < north.size() && k + 1 < south.size(); ++k) {
        if (straddles_jump(north, south, k)) continue;
        d += "M " + svg_xy(north[k]) + " L " + svg_xy(north[k + 1]) + " L " +
             svg_xy(south[k + 1]) + " L " + svg_xy(south[k]) + " Z ";
    }
    return d;
}

bool has_matching_limits(const std::vector<GeoPoint>& north,
                         const std::vector<GeoPoint>& south) {
    return !north.empty() && north.size() == south.size();
}

void write_points(std::ostream& out, const std::vector<GeoPoint>& points) {
    out << "  <polyline points=\"";
    for (const auto& pt : points) out << svg_xy(pt) << " ";
}

void write_line(const Canvas& canvas, const std::vector<GeoPoint>& pts,
                const LineStyle& style) {
    auto& out = canvas.out;
    for (const auto& segment : continuous_segments(pts)) {
        write_points(out, segment);
        out << "\" fill=\"none\" stroke=\"" << style.color
            << "\" stroke-width=\"" << style.width / canvas.zoom
            << "\" stroke-linecap=\"round\" ";
        if (style.is_dashed)
            out << "stroke-dasharray=\"" << LINE_DASH / canvas.zoom << ","
                << LINE_DASH / canvas.zoom << "\" ";
        out << "opacity=\"" << style.opacity << "\" />\n";
    }
}

void write_bands(const Canvas& canvas, const OccultationPath& path,
                 size_t index, const std::string& color) {
    if (has_matching_limits(path.sigma1_north, path.sigma1_south))
        canvas.out << "  <path fill=\"" << color
                   << "\" fill-opacity=\"0.12\" d=\""
                   << band_path(path.sigma1_north, path.sigma1_south)
                   << "\" />\n";
    if (has_matching_limits(path.shadow_north, path.shadow_south))
        canvas.out << "  <path fill=\"url(#grad" << index
                   << ")\" fill-opacity=\"0.7\" d=\""
                   << band_path(path.shadow_north, path.shadow_south)
                   << "\" />\n";
}

void write_lines(const Canvas& canvas, const OccultationPath& path,
                 const std::string& color) {
    const LineStyle sigma{color, SIGMA_LINE_WIDTH, SIGMA_LINE_OPACITY, true};
    const LineStyle shadow{color, SHADOW_LINE_WIDTH, SHADOW_LINE_OPACITY,
                           false};
    write_line(canvas, path.sigma1_north, sigma);
    write_line(canvas, path.sigma1_south, sigma);
    write_line(canvas, path.shadow_north, shadow);
    write_line(canvas, path.shadow_south, shadow);
    write_line(canvas, path.center_line,
               {color, CENTRE_LINE_WIDTH, CENTRE_LINE_OPACITY, false});
}

void write_marker(const Canvas& canvas, const TimeMarker& marker,
                  const std::string& color) {
    const double mx = lon_to_svg(marker.point.lon.to_deg());
    const double my = lat_to_svg(marker.point.lat.to_deg());
    const double zoom = canvas.zoom;
    canvas.out << "  <circle cx=\"" << mx << "\" cy=\"" << my << "\" r=\""
               << MARKER_RADIUS / zoom << "\" fill=\"" << color << "\" />\n";
    canvas.out << "  <text x=\"" << mx + MARKER_LABEL_DX / zoom << "\" y=\""
               << my + MARKER_LABEL_DY / zoom
               << "\" fill=\"#0f172a\" font-size=\""
               << MARKER_FONT_SIZE / zoom
               << "\" font-weight=\"bold\" stroke=\"#ffffff\" stroke-width=\""
               << MARKER_HALO_WIDTH / zoom << "\" paint-order=\"stroke\">"
               << marker.label << "</text>\n";
}

}  // namespace

void write_terminator(const Canvas& canvas,
                      const std::vector<GeoPoint>& points) {
    for (const auto& segment : continuous_segments(points)) {
        write_points(canvas.out, segment);
        canvas.out << "\" fill=\"none\" stroke=\"#facc15\" stroke-width=\""
                   << TERMINATOR_WIDTH / canvas.zoom
                   << "\" stroke-dasharray=\""
                   << TERMINATOR_DASH / canvas.zoom << ","
                   << TERMINATOR_GAP / canvas.zoom << "\" opacity=\"0.6\" />\n";
    }
}

void write_track(const Canvas& canvas, const MapLayers& layers,
                 size_t index) {
    const OccultationPath& path = layers.paths[index];
    const std::string color = color_of(layers, index, "#ffffff");
    write_bands(canvas, path, index, color);
    write_lines(canvas, path, color);
    for (const auto& marker : path.markers)
        write_marker(canvas, marker, color);
}

}  // namespace astdyn::astrometry::global_svg

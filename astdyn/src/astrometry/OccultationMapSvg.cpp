#include "OccultationMapSvg.hpp"

#include "OccultationMapperConstants.hpp"

#include <fstream>

namespace astdyn::astrometry::map_svg {

namespace {

/// Plate carree around a centre point, in pixels.
struct LocalProjection {
    double center_lon_deg;
    double center_lat_deg;
    double px_per_deg;
    double centre_x;
    double centre_y;

    double x(double lon_deg) const {
        return (lon_deg - center_lon_deg) * px_per_deg + centre_x;
    }
    double y(double lat_deg) const {
        return (center_lat_deg - lat_deg) * px_per_deg + centre_y;
    }
    void point(std::ostream& out, const GeoPoint& pt) const {
        out << x(pt.lon.to_deg()) << "," << y(pt.lat.to_deg());
    }
};

const GeoPoint& middle_point(const OccultationPath& path) {
    return path.center_line[path.center_line.size() / 2];
}

void write_polyline_points(std::ostream& out, const LocalProjection& proj,
                           const std::vector<GeoPoint>& points) {
    for (const auto& pt : points) {
        proj.point(out, pt);
        out << " ";
    }
}

void write_graticule(std::ostream& out, const LocalProjection& proj) {
    using local_svg::GRATICULE_HALF_SPAN_DEG;
    out << "  <g stroke=\"#1e293b\" stroke-width=\"1\">\n";
    for (int i = -GRATICULE_HALF_SPAN_DEG; i <= GRATICULE_HALF_SPAN_DEG; ++i) {
        const double y = proj.y(proj.center_lat_deg + i);
        const double x = proj.x(proj.center_lon_deg + i);
        out << "    <line x1=\"0\" y1=\"" << y << "\" x2=\"800\" y2=\"" << y
            << "\"/>\n";
        out << "    <line x1=\"" << x << "\" y1=\"0\" x2=\"" << x
            << "\" y2=\"800\"/>\n";
    }
    out << "  </g>\n";
}

void write_shadow_and_centre(std::ostream& out, const LocalProjection& proj,
                             const OccultationPath& path,
                             const std::string& color) {
    out << "  <path fill=\"" << color << "\" fill-opacity=\"0.15\" d=\"M ";
    write_polyline_points(out, proj, path.shadow_north);
    for (auto it = path.shadow_south.rbegin(); it != path.shadow_south.rend();
         ++it) {
        out << "L ";
        proj.point(out, *it);
        out << " ";
    }
    out << "Z\" />\n";
    out << "  <polyline points=\"";
    write_polyline_points(out, proj, path.center_line);
    out << "\" fill=\"none\" stroke=\"" << color
        << "\" stroke-width=\"3\" />\n";
}

}  // namespace

void write_path_svg(const OccultationPath& path, const std::string& filename) {
    if (path.center_line.empty()) return;
    std::ofstream out(filename);
    out << "<svg viewBox=\"0 0 800 600\" xmlns=\"http://www.w3.org/2000/svg\" "
           "style=\"background:#0b0e14\">\n";
    const GeoPoint& centre = middle_point(path);
    const LocalProjection proj{centre.lon.to_deg(), centre.lat.to_deg(),
                               local_svg::PATH_PX_PER_DEG,
                               local_svg::PATH_CENTRE_X,
                               local_svg::PATH_CENTRE_Y};
    out << "  <polyline points=\"";
    write_polyline_points(out, proj, path.center_line);
    out << "\" fill=\"none\" stroke=\"#ff4444\" stroke-width=\"2\" />\n";
    out << "</svg>\n";
}

void write_comparison_svg(const OccultationPath& first,
                          const OccultationPath& second,
                          const std::string& filename) {
    if (first.center_line.empty() || second.center_line.empty()) return;
    std::ofstream out(filename);
    out << "<svg viewBox=\"0 0 800 800\" xmlns=\"http://www.w3.org/2000/svg\" "
           "style=\"background:#0f172a\">\n";
    const GeoPoint& centre = middle_point(second);
    const LocalProjection proj{centre.lon.to_deg(), centre.lat.to_deg(),
                               local_svg::COMPARISON_PX_PER_DEG,
                               local_svg::COMPARISON_CENTRE,
                               local_svg::COMPARISON_CENTRE};
    write_graticule(out, proj);
    write_shadow_and_centre(out, proj, first, "#06b6d4");
    write_shadow_and_centre(out, proj, second, "#ef4444");
    out << "</svg>\n";
}

}  // namespace astdyn::astrometry::map_svg

#include "OccultationMapKml.hpp"

#include "OccultationMapperConstants.hpp"

#include <fstream>
#include <iomanip>
#include <ostream>

namespace astdyn::astrometry::map_kml {

namespace {

/// Name, style and indentation of a placemark.
struct Placemark {
    std::string name;
    std::string style;
    std::string indent;
};

void write_document_start(std::ostream& out, const std::string& name) {
    out << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
    out << "<kml xmlns=\"http://www.opengis.net/kml/2.2\">\n";
    out << "<Document>\n";
    out << "  <name>" << name << "</name>\n";
    out << "  <Style id=\"centerLine\"><LineStyle><color>ff0000ff</color>"
           "<width>4</width></LineStyle></Style>\n";
    out << "  <Style id=\"shadowLimit\"><LineStyle><color>ffff0000</color>"
           "<width>2</width></LineStyle></Style>\n";
    out << "  <Style id=\"sigmaLimit\"><LineStyle><color>ff0000ff</color>"
           "<width>1</width><dashArray>5,5</dashArray></LineStyle>"
           "</Style>\n";
    out << "  <Style id=\"shadowArea\"><PolyStyle><color>40ffffff</color>"
           "<fill>1</fill><outline>0</outline></PolyStyle></Style>\n";
    out << "  <Style id=\"sigmaArea\"><PolyStyle><color>200000ff</color>"
           "<fill>1</fill><outline>0</outline></PolyStyle></Style>\n";
}

void write_coordinate(std::ostream& out, const GeoPoint& pt) {
    out << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
}

void write_line(std::ostream& out, const Placemark& mark,
                const std::vector<GeoPoint>& points) {
    out << mark.indent << "<Placemark><name>" << mark.name
        << "</name><styleUrl>#" << mark.style << "</styleUrl>\n";
    out << mark.indent
        << "  <LineString><tessellate>1</tessellate><coordinates>\n";
    for (const auto& pt : points) write_coordinate(out, pt);
    out << mark.indent << "  </coordinates></LineString></Placemark>\n";
}

/// From the first centre-line point on, coordinates have six decimals.
void write_centre_line(std::ostream& out, const Placemark& mark,
                       const std::vector<GeoPoint>& points) {
    if (!points.empty())
        out << std::fixed << std::setprecision(COORDINATE_DECIMALS);
    write_line(out, mark, points);
}

/// Area between two limits, closed on the first northern point.
void write_area(std::ostream& out, const Placemark& mark,
                const std::vector<GeoPoint>& north,
                const std::vector<GeoPoint>& south) {
    out << mark.indent << "<Placemark><name>" << mark.name
        << "</name><styleUrl>#" << mark.style << "</styleUrl>\n";
    out << mark.indent
        << "  <Polygon><tessellate>1</tessellate><outerBoundaryIs>"
           "<LinearRing><coordinates>\n";
    for (const auto& pt : north) write_coordinate(out, pt);
    for (auto it = south.rbegin(); it != south.rend(); ++it)
        write_coordinate(out, *it);
    write_coordinate(out, north[0]);
    out << mark.indent
        << "  </coordinates></LinearRing></outerBoundaryIs></Polygon>"
           "</Placemark>\n";
}

void write_shadow(std::ostream& out, const OccultationPath& path) {
    if (path.shadow_north.empty()) return;
    write_line(out, {"North Shadow Limit", "shadowLimit", "  "},
               path.shadow_north);
    write_line(out, {"South Shadow Limit", "shadowLimit", "  "},
               path.shadow_south);
    write_area(out, {"Shadow Path", "shadowArea", "  "}, path.shadow_north,
               path.shadow_south);
}

void write_sigma(std::ostream& out, const OccultationPath& path) {
    if (path.sigma1_north.empty()) return;
    write_line(out, {"1-Sigma North (Uncertainty)", "sigmaLimit", "  "},
               path.sigma1_north);
    write_line(out, {"1-Sigma South (Uncertainty)", "sigmaLimit", "  "},
               path.sigma1_south);
    write_area(out, {"1-Sigma Zone", "sigmaArea", "  "}, path.sigma1_north,
               path.sigma1_south);
}

void write_folder(std::ostream& out, const OccultationPath& path,
                  const std::string& label) {
    out << "  <Folder>\n";
    out << "    <name>" << label << "</name>\n";
    if (!path.description.empty())
        out << "    <description>" << path.description << "</description>\n";
    write_centre_line(out, {"Center " + label, "centerLine", "    "},
                      path.center_line);
    if (!path.shadow_north.empty())
        write_area(out, {"Shadow " + label, "shadowArea", "    "},
                   path.shadow_north, path.shadow_south);
    out << "  </Folder>\n";
}

}  // namespace

void write_path_kml(const OccultationPath& path, const std::string& filename) {
    std::ofstream out(filename);
    write_document_start(out, "Occultation Path");
    write_centre_line(out, {"Nominal Center", "centerLine", "  "},
                      path.center_line);
    write_shadow(out, path);
    write_sigma(out, path);
    out << "</Document>\n</kml>\n";
}

bool write_system_kml(const std::vector<OccultationPath>& paths,
                      const std::vector<std::string>& labels,
                      const std::string& filename) {
    std::ofstream out(filename);
    write_document_start(out, "Multi-body Occultation System");
    for (size_t i = 0; i < paths.size(); ++i) {
        const std::string label =
            i < labels.size() ? labels[i] : "Body " + std::to_string(i);
        write_folder(out, paths[i], label);
    }
    out << "</Document>\n</kml>\n";
    out.close();
    return !out.fail();
}

}  // namespace astdyn::astrometry::map_kml

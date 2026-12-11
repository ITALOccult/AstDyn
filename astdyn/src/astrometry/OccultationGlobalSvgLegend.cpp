#include "OccultationGlobalSvg.hpp"

#include "OccultationMapperConstants.hpp"

namespace astdyn::astrometry::global_svg {

namespace {

using namespace legend;

/// Top-left corner of the legend and the 1/zoom unit of its layout.
struct LegendFrame {
    double x;
    double y;
    double unit;
};

std::string label_of(const MapLayers& layers, size_t index) {
    return index < layers.labels.size() ? layers.labels[index]
                                        : "Path " + std::to_string(index);
}

void write_title(std::ostream& out, const LegendFrame& f) {
    out << "  <rect x=\"" << f.x << "\" y=\"" << f.y << "\" width=\""
        << BOX_WIDTH * f.unit << "\" height=\"" << BOX_HEIGHT * f.unit
        << "\" rx=\"" << BOX_RADIUS * f.unit
        << "\" fill=\"#ffffff\" fill-opacity=\"0.95\" stroke=\"#cbd5e1\" "
           "stroke-width=\""
        << 2 * f.unit << "\" />\n";
    out << "  <text x=\"" << f.x + TEXT_X * f.unit << "\" y=\""
        << f.y + TITLE_Y * f.unit << "\" fill=\"#0f172a\" font-size=\""
        << TITLE_SIZE * f.unit
        << "\" font-weight=\"900\">ASTDYN PRECISION MAP</text>\n";
    out << "  <text x=\"" << f.x + TEXT_X * f.unit << "\" y=\""
        << f.y + SUBTITLE_Y * f.unit << "\" fill=\"#0284c7\" font-size=\""
        << SUBTITLE_SIZE * f.unit
        << "\">High-Fidelity Multi-Body Dynamics</text>\n";
}

void write_swatch(std::ostream& out, const LegendFrame& f, double row_y,
                  const std::string& color) {
    out << "  <rect x=\"" << f.x << "\" y=\"" << row_y - SWATCH_TOP * f.unit
        << "\" width=\"" << SWATCH_SIZE * f.unit << "\" height=\""
        << SWATCH_SIZE * f.unit << "\" rx=\"" << SWATCH_RADIUS * f.unit
        << "\" fill=\"" << color << "\" />\n";
}

void write_band_key(std::ostream& out, const LegendFrame& f, double row_y,
                    const std::string& color) {
    out << "  <rect x=\"" << f.x << "\" y=\"" << row_y + BAND_TOP * f.unit
        << "\" width=\"" << SWATCH_SIZE * f.unit << "\" height=\""
        << BAND_HEIGHT * f.unit << "\" rx=\"" << BAND_RADIUS * f.unit
        << "\" fill=\"" << color
        << "\" fill-opacity=\"0.3\" stroke=\"#0f172a\" stroke-width=\""
        << BAND_STROKE * f.unit << "\" stroke-dasharray=\""
        << BAND_DASH * f.unit << "," << BAND_GAP * f.unit << "\" />\n";
    out << "  <text x=\"" << f.x + LABEL_X * f.unit << "\" y=\""
        << row_y + NOTE_DY * f.unit << "\" fill=\"#475569\" font-size=\""
        << NOTE_SIZE * f.unit << "\">1-sigma Uncertainty Corridor</text>\n";
}

void write_row(std::ostream& out, const LegendFrame& f,
               const MapLayers& layers, size_t index) {
    const std::string color = color_of(layers, index, "#0f172a");
    const double row_y = f.y + FIRST_ROW_Y * f.unit +
                         static_cast<double>(index) * ROW_HEIGHT * f.unit;
    write_swatch(out, f, row_y, color);
    out << "  <text x=\"" << f.x + LABEL_X * f.unit << "\" y=\""
        << row_y + LABEL_DY * f.unit << "\" fill=\"#0f172a\" font-size=\""
        << LABEL_SIZE * f.unit << "\">" << label_of(layers, index)
        << "</text>\n";
    write_band_key(out, f, row_y, color);
}

}  // namespace

void write_legend(const Canvas& canvas, const ViewBox& box,
                  const MapLayers& layers) {
    const double unit = 1.0 / canvas.zoom;
    const double margin = MARGIN * unit;
    const LegendFrame frame{box.x + margin, box.y + margin, unit};
    write_title(canvas.out, frame);
    for (size_t i = 0; i < layers.paths.size(); ++i)
        write_row(canvas.out, frame, layers, i);
}

}  // namespace astdyn::astrometry::global_svg

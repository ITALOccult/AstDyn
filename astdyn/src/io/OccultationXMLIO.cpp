/**
 * @file OccultationXMLIO.cpp
 * @brief Reader/writer for Occult4's "occelmnt" XML format.
 *
 * Field order follows Occult4's published specification; see
 * OccultationEvent.hpp.
 */
#include "astdyn/io/OccultationXMLIO.hpp"
#include <cmath>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdexcept>

namespace astdyn::io {
namespace {

/// Value of <tag>...</tag> within @p src, or an empty string when absent.
std::string extract_tag(const std::string& src, const std::string& tag) {
    const std::string open = "<" + tag + ">";
    const std::string close = "</" + tag + ">";
    const auto a = src.find(open);
    if (a == std::string::npos) return {};
    const auto b = src.find(close, a);
    if (b == std::string::npos) return {};
    return src.substr(a + open.size(), b - a - open.size());
}

std::string trim(const std::string& s) {
    const auto a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return {};
    const auto b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

/// Fields are comma-separated and may legitimately be empty (e.g. the K2 flag).
std::vector<std::string> split(const std::string& csv) {
    std::vector<std::string> out;
    std::stringstream ss(csv);
    std::string item;
    while (std::getline(ss, item, ',')) out.push_back(trim(item));
    return out;
}

/// The <Errors> path-width field is stored with an offset of one: Occult4
/// writes 60.015 for the 59.015 its page shows, and OccultWatcher Cloud shows
/// our unshifted 0.020 as -0.980. Zero stays zero: it means "not computed".
constexpr double OCCELMNT_PATH_WIDTH_OFFSET = 1.0;

double path_widths_record(double path_widths) {
    return path_widths > 0.0 ? path_widths + OCCELMNT_PATH_WIDTH_OFFSET : 0.0;
}

double path_widths_from_record(double record) {
    return record > 0.0 ? record - OCCELMNT_PATH_WIDTH_OFFSET : 0.0;
}

/// Field @p i as a double, or @p fallback when missing or unparsable.
double num(const std::vector<std::string>& f, size_t i, double fallback = 0.0) {
    if (i >= f.size() || f[i].empty()) return fallback;
    try {
        return std::stod(f[i]);
    } catch (...) {
        return fallback;
    }
}

int inum(const std::vector<std::string>& f, size_t i, int fallback = 0) {
    if (i >= f.size() || f[i].empty()) return fallback;
    try {
        return std::stoi(f[i]);
    } catch (...) {
        return fallback;
    }
}

std::string str(const std::vector<std::string>& f, size_t i) {
    return i < f.size() ? f[i] : std::string{};
}

/// Occult4 writes the JWST flag as True/False; accept 1/0 as the spec allows.
bool flag(const std::vector<std::string>& f, size_t i) {
    const std::string v = str(f, i);
    return v == "True" || v == "true" || v == "1";
}

}  // namespace

OccultationEvent OccultationXMLIO::parse_event_node(const std::string& xml) {
    OccultationEvent ev;

    {  // <Elements> source, duration, y, m, d, UT, x, y, dX, dY, d2X, d2Y, d3X,
       // d3Y
        const auto f = split(extract_tag(xml, "Elements"));
        ev.elements_source = str(f, 0);
        ev.duration_s = num(f, 1);
        ev.year = inum(f, 2);
        ev.month = inum(f, 3);
        ev.day = inum(f, 4);
        ev.ut_closest_h = num(f, 5);
        ev.x = num(f, 6);
        ev.y = num(f, 7);
        ev.dx = num(f, 8);
        ev.dy = num(f, 9);
        ev.d2x = num(f, 10);
        ev.d2y = num(f, 11);
        ev.d3x = num(f, 12);
        ev.d3y = num(f, 13);
    }
    {  // <Earth> SubstellarLong, SubstellarLat, SubsolarLong, SubsolarLat, JWST
        const auto f = split(extract_tag(xml, "Earth"));
        ev.substellar_lon_deg = num(f, 0);
        ev.substellar_lat_deg = num(f, 1);
        ev.subsolar_lon_deg = num(f, 2);
        ev.subsolar_lat_deg = num(f, 3);
        ev.jwst = flag(f, 4);
    }
    {  // <Star>
        const auto f = split(extract_tag(xml, "Star"));
        ev.star_id = str(f, 0);
        ev.star_ra_h = num(f, 1);
        ev.star_dec_deg = num(f, 2);
        ev.mag_b = num(f, 3, 99.0);
        ev.mag_v = num(f, 4, 99.0);
        ev.mag_r = num(f, 5, 99.0);
        ev.star_diameter_mas = num(f, 6);
        ev.double_star_code = inum(f, 7);
        ev.k2_flag = str(f, 8);
        ev.star_app_ra_h = num(f, 9);
        ev.star_app_dec_deg = num(f, 10);
        ev.mag_drop_v = num(f, 11);
        ev.mag_drop_r = num(f, 12);
        ev.mag_drops_adjusted = inum(f, 13);
        ev.bright_nearby_count = inum(f, 14, -1);
        ev.total_nearby_count = inum(f, 15, -1);
    }
    {  // <Object>
        const auto f = split(extract_tag(xml, "Object"));
        ev.object_number = str(f, 0);
        ev.object_name = str(f, 1);
        ev.object_mag = num(f, 2);
        ev.diameter_km = num(f, 3);
        ev.distance_au = num(f, 4);
        ev.n_rings = inum(f, 5);
        ev.n_moons = inum(f, 6);
        ev.d_ra_s_hr = num(f, 7);
        ev.d_dec_as_hr = num(f, 8);
        ev.taxonomy = str(f, 9);
        ev.diameter_uncertainty_km = num(f, 10);
        ev.moon_in_planet_shadow = inum(f, 11);
        ev.mag_v_asteroid = num(f, 12);
        ev.mag_r_asteroid = num(f, 13);
    }
    {  // <Orbit> equinox, MA, yr, month, day, peri, node, i, e, a, q, H0, LogR,
       // G
        const auto f = split(extract_tag(xml, "Orbit"));
        if (!f.empty()) {
            ev.equinox = num(f, 0);
            ev.mean_anomaly_deg = num(f, 1);
            ev.epoch_year = inum(f, 2);
            ev.epoch_month = inum(f, 3);
            ev.epoch_day = inum(f, 4);
            ev.peri_deg = num(f, 5);
            ev.node_deg = num(f, 6);
            ev.inclination_deg = num(f, 7);
            ev.eccentricity = num(f, 8);
            ev.semi_major_axis_au = num(f, 9);
            ev.perihelion_au = num(f, 10);
            ev.h0 = num(f, 11);
            ev.coeff_log_r = num(f, 12);
            ev.g_param = num(f, 13, 0.15);
        }
    }
    {  // <Errors>
        const auto f = split(extract_tag(xml, "Errors"));
        ev.err_path_widths = path_widths_from_record(num(f, 0));
        ev.err_major_as = num(f, 1);
        ev.err_minor_as = num(f, 2);
        ev.err_pa_deg = num(f, 3);
        ev.err_1sigma_as = num(f, 4);
        ev.error_basis = str(f, 5);
        ev.reliability = num(f, 6, -1.0);
        ev.duplicate_source = inum(f, 7, -1);
        ev.non_gaia_pm = inum(f, 8, -1);
        ev.pm_added_from_ucac4 = inum(f, 9, -1);
    }
    {  // <ID> id, MJD of the prediction calculation
        const auto f = split(extract_tag(xml, "ID"));
        ev.event_id = str(f, 0);
        ev.prediction_mjd = num(f, 1);
    }
    return ev;
}

namespace {

/// Occult4 ends every line with CRLF (StreamWriter.WriteLine on Windows), and
/// its reader -- the one OccultWatcher shares -- scans the file line by line.
constexpr const char* EOL = "\r\n";

/// A magnitude is usable if it lies in a plausible range.
bool mag_disponibile(double m) { return m > -2.0 && m < 30.0 && m != 0.0; }

/// Star magnitudes as Occult4 writes them: always a number. A missing B or R
/// is derived from the other with Occult4's own relation (V = (R + 0.54 B) /
/// 1.54); with neither, 0.00 -- the value its reader treats as "unknown".
/// An empty field would be read as 25 by Occult4 but is not guaranteed to be
/// accepted by every reader of the format.
struct MagnitudiBVR {
    double b, v, r;
};

MagnitudiBVR magnitudini_occult4(const OccultationEvent& ev) {
    const bool has_b = mag_disponibile(ev.mag_b),
               has_v = mag_disponibile(ev.mag_v),
               has_r = mag_disponibile(ev.mag_r);
    MagnitudiBVR m{has_b ? ev.mag_b : 0.0, has_v ? ev.mag_v : 0.0,
                   has_r ? ev.mag_r : 0.0};
    if (has_v && !has_b && has_r) m.b = (1.54 * m.v - m.r) / 0.54;
    if (has_v && has_b && !has_r) m.r = 1.54 * m.v - 0.54 * m.b;
    return m;
}

std::string f(double v, int decimali) {
    std::ostringstream o;
    o << std::fixed << std::setprecision(decimali) << v;
    return o.str();
}

/// Angolo riportato in [0, 360). Occult4 scrive l'anomalia media convertendo da
/// radianti gia' normalizzati; noi potremmo averla negativa dopo un fit.
double in_giro(double deg) {
    double a = std::fmod(deg, 360.0);
    return (a < 0.0) ? a + 360.0 : a;
}

}  // namespace

std::string OccultationXMLIO::format_event_node(const OccultationEvent& ev) {
    // Field by field the layout and the decimals of Occult4's
    // OccultationElements.XML_Elements(): its reader parses most fields with
    // double.Parse, so an empty field is not "missing" but an exception.
    return "  <Event>" + std::string(EOL) + elements_line(ev) + earth_line(ev) +
           star_line(ev) + object_line(ev) + orbit_line(ev) + errors_line(ev) +
           id_line(ev) + "  </Event>" + EOL;
}

std::string OccultationXMLIO::elements_line(const OccultationEvent& ev) {
    return "    <Elements>" + ev.elements_source + "," + f(ev.duration_s, 2) +
           "," + std::to_string(ev.year) + "," + std::to_string(ev.month) +
           "," + std::to_string(ev.day) + "," + f(ev.ut_closest_h, 7) + "," +
           f(ev.x, 7) + "," + f(ev.y, 7) + "," + f(ev.dx, 7) + "," +
           f(ev.dy, 7) + "," + f(ev.d2x, 7) + "," + f(ev.d2y, 7) + "," +
           f(ev.d3x, 7) + "," + f(ev.d3y, 7) + "</Elements>" + EOL;
}

std::string OccultationXMLIO::earth_line(const OccultationEvent& ev) {
    return "    <Earth>" + f(ev.substellar_lon_deg, 4) + "," +
           f(ev.substellar_lat_deg, 4) + "," + f(ev.subsolar_lon_deg, 2) + "," +
           f(ev.subsolar_lat_deg, 2) + "," + (ev.jwst ? "True" : "False") +
           "</Earth>" + EOL;
}

std::string OccultationXMLIO::star_line(const OccultationEvent& ev) {
    const auto m = magnitudini_occult4(ev);
    return "    <Star>" + ev.star_id + "," + f(ev.star_ra_h, 8) + "," +
           f(ev.star_dec_deg, 7) + "," + f(m.b, 2) + "," + f(m.v, 2) + "," +
           f(m.r, 2) + "," + f(ev.star_diameter_mas, 1) + "," +
           std::to_string(ev.double_star_code) + "," + ev.k2_flag + "," +
           f(ev.star_app_ra_h, 8) + "," + f(ev.star_app_dec_deg, 7) + "," +
           f(ev.mag_drop_v, 2) + "," + f(ev.mag_drop_r, 2) + "," +
           std::to_string(ev.mag_drops_adjusted) + "," +
           std::to_string(ev.bright_nearby_count) + "," +
           std::to_string(ev.total_nearby_count) + "</Star>" + EOL;
}

std::string OccultationXMLIO::object_line(const OccultationEvent& ev) {
    // The trailing comma after MagR is Occult4's: it writes "{0:f2}," for both.
    return "    <Object>" + ev.object_number + "," + ev.object_name + "," +
           f(ev.object_mag, 2) + "," + f(ev.diameter_km, 3) + "," +
           f(ev.distance_au, 4) + "," + std::to_string(ev.n_rings) + "," +
           std::to_string(ev.n_moons) + "," + f(ev.d_ra_s_hr, 3) + "," +
           f(ev.d_dec_as_hr, 2) + "," + ev.taxonomy + "," +
           f(ev.diameter_uncertainty_km, 1) + "," +
           std::to_string(ev.moon_in_planet_shadow) + "," +
           f(ev.mag_v_asteroid, 2) + "," + f(ev.mag_r_asteroid, 2) +
           ",</Object>" + EOL;
}

std::string OccultationXMLIO::orbit_line(const OccultationEvent& ev) {
    return "    <Orbit>" + std::to_string(static_cast<int>(ev.equinox)) + "," +
           f(in_giro(ev.mean_anomaly_deg), 4) + "," +
           std::to_string(ev.epoch_year) + "," +
           std::to_string(ev.epoch_month) + "," + std::to_string(ev.epoch_day) +
           "," + f(ev.peri_deg, 4) + "," + f(ev.node_deg, 4) + "," +
           f(ev.inclination_deg, 4) + "," + f(ev.eccentricity, 5) + "," +
           f(ev.semi_major_axis_au, 5) + "," + f(ev.perihelion_au, 5) + "," +
           f(ev.h0, 2) + "," + f(ev.coeff_log_r, 1) + "," + f(ev.g_param, 2) +
           "</Orbit>" + EOL;
}

std::string OccultationXMLIO::errors_line(const OccultationEvent& ev) {
    return "    <Errors>" + f(path_widths_record(ev.err_path_widths), 3) + "," +
           f(ev.err_major_as, 4) + "," + f(ev.err_minor_as, 4) + "," +
           f(ev.err_pa_deg, 0) + "," + f(ev.err_1sigma_as, 4) + "," +
           ev.error_basis + "," + f(ev.reliability, 2) + "," +
           std::to_string(ev.duplicate_source) + "," +
           std::to_string(ev.non_gaia_pm) + "," +
           std::to_string(ev.pm_added_from_ucac4) + "</Errors>" + EOL;
}

std::string OccultationXMLIO::id_line(const OccultationEvent& ev) {
    return "    <ID>" + ev.event_id + "," + f(ev.prediction_mjd, 4) + "</ID>" +
           EOL;
}

std::vector<std::string> OccultationXMLIO::split_csv(const std::string& csv) {
    return split(csv);
}

std::vector<OccultationEvent> OccultationXMLIO::read_string(
    const std::string& xml) {
    std::vector<OccultationEvent> events;
    size_t pos = 0;
    const std::string open = "<Event>", close = "</Event>";
    while ((pos = xml.find(open, pos)) != std::string::npos) {
        const auto end = xml.find(close, pos);
        if (end == std::string::npos) break;
        events.push_back(
            parse_event_node(xml.substr(pos, end - pos + close.size())));
        pos = end + close.size();
    }
    return events;
}

std::vector<OccultationEvent> OccultationXMLIO::read_file(
    const std::string& filename) {
    std::ifstream in(filename);
    if (!in) return {};
    std::stringstream buf;
    buf << in.rdbuf();
    return read_string(buf.str());
}

std::string OccultationXMLIO::write_string(
    const std::vector<OccultationEvent>& events) {
    std::stringstream ss;
    // No XML declaration: Occult4 and OccultWatcher reject the file when one is
    // present ("The file is not occelmnt XML file"), and Occult4's own output
    // starts straight at <Occultations>.
    ss << "<Occultations>" << EOL;
    for (const auto& ev : events) ss << format_event_node(ev);
    ss << "</Occultations>" << EOL;
    return ss.str();
}

bool OccultationXMLIO::write_file(const std::vector<OccultationEvent>& events,
                                  const std::string& filename) {
    // Binary: the CRLF of OccultWatcher is written explicitly, text mode on
    // Windows would turn it into CR CR LF.
    std::ofstream out(filename, std::ios::binary);
    if (!out) return false;
    out << write_string(events);
    return out.good();
}

}  // namespace astdyn::io

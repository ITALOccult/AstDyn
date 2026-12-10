/**
 * @file OccultationMapper.cpp
 */

#include <algorithm>
#include <sstream>
#include "astdyn/astrometry/OccultationMapper.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Woverlength-strings"
#endif
#include "astdyn/astrometry/WorldMapData.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#ifdef __clang__
#pragma clang diagnostic pop
#endif
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include <fstream>
#include <cmath>
#include <iostream>
#include <iomanip>

namespace astdyn::astrometry {

double OccultationMapper::compute_era(const time::EpochUTC& t) {
    double dut1 = time::get_dut1(t.mjd());
    double jd_ut1 =
        time::mjd_to_jd(t.mjd() + dut1 / constants::SECONDS_PER_DAY);
    double d = jd_ut1 - 2451545.0;
    double era = std::fmod(
        (0.7790572732640 + 1.00273781191135448 * d) * constants::TWO_PI,
        constants::TWO_PI);
    return (era < 0) ? era + constants::TWO_PI : era;
}

std::optional<GeoPoint> OccultationMapper::project_to_earth(
    const physics::Distance& xi, const physics::Distance& eta,
    const RightAscension& ra, const Declination& dec, const time::EpochUTC& t) {
    // Distinct epoch types: TT drives precession-nutation, UT1 drives the Earth
    // rotation. Swapping them is now a compile error rather than a ~30 km one.
    const time::EpochTT tt = time::to_tt(t);
    const time::EpochUT1 ut1 = time::to_ut1(t);

    // The star direction is tagged GCRF, so shadow_point() can only compose it
    // with the full W*R*Q chain; ERA alone would not bind.
    const double a = ra.to_rad(), d = dec.to_rad();
    const auto star_dir = math::Direction<core::GCRF>::from_xyz(
        std::cos(d) * std::cos(a), std::cos(d) * std::sin(a), std::sin(d));

    const auto sp = coordinates::shadow_point({xi, eta, star_dir}, tt, ut1);
    if (!sp) return std::nullopt;  // the axis misses the Earth

    // sp->lat is a GeodeticLatitude: a geocentric one could not have got here.
    return GeoPoint{sp->lat.angle(), sp->lon};
}

OccultationPath OccultationMapper::compute_path(
    const OccultationParameters& params, const RightAscension& star_ra,
    const Declination& star_dec, const physics::Distance& asteroid_diameter,
    const time::EpochUTC& tca_utc,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
    const time::TimeDuration& duration) {
    OccultationPath path;
    path.tca = params.t_ca;
    path.shadow_width = asteroid_diameter;
    const int steps = 600;
    time::TimeDuration dt = duration / static_cast<double>(steps);

    for (int i = -steps / 2; i <= steps / 2; ++i) {
        time::TimeDuration dt_step = dt * static_cast<double>(i);
        auto pt = calculate_geopoint_at_epoch(
            params, star_ra, star_dec, dt_step, physics::Distance::zero());
        if (pt) {
            path.center_line.push_back(*pt);
            add_time_marker(path, *pt, dt_step, tca_utc);
        }

        double w2 = path.shadow_width.to_m() / 2.0;
        double sigma = params.cross_track_uncertainty.to_m();

        auto n = calculate_geopoint_at_epoch(params, star_ra, star_dec, dt_step,
                                             physics::Distance::from_m(-w2));
        auto s = calculate_geopoint_at_epoch(params, star_ra, star_dec, dt_step,
                                             physics::Distance::from_m(w2));
        if (n) path.shadow_north.push_back(*n);
        if (s) path.shadow_south.push_back(*s);

        auto sn = calculate_geopoint_at_epoch(
            params, star_ra, star_dec, dt_step,
            physics::Distance::from_m(-(w2 + sigma)));
        auto ss =
            calculate_geopoint_at_epoch(params, star_ra, star_dec, dt_step,
                                        physics::Distance::from_m(w2 + sigma));
        if (sn) path.sigma1_north.push_back(*sn);
        if (ss) path.sigma1_south.push_back(*ss);
    }
    return path;
}

namespace {

Eigen::Vector3d unit_vector(double lon_rad, double lat_rad) {
    return {std::cos(lat_rad) * std::cos(lon_rad),
            std::cos(lat_rad) * std::sin(lon_rad), std::sin(lat_rad)};
}

double altitude_deg(const Eigen::Vector3d& zenith,
                    const Eigen::Vector3d& direction) {
    return std::asin(std::clamp(zenith.dot(direction), -1.0, 1.0)) *
           constants::RAD_TO_DEG;
}

/// Low-precision Sun (Astronomical Almanac, about 0.01 deg): plenty for a
/// twilight cut, and it needs no ephemeris file.
Eigen::Vector3d analytic_sun_direction(const time::EpochTDB& t) {
    const double days = time::mjd_to_jd(t.mjd()) - 2451545.0;
    const double mean_longitude_deg = 280.460 + 0.9856474 * days;
    const double mean_anomaly_rad =
        (357.528 + 0.9856003 * days) * constants::DEG_TO_RAD;
    const double longitude_rad =
        (mean_longitude_deg + 1.915 * std::sin(mean_anomaly_rad) +
         0.020 * std::sin(2.0 * mean_anomaly_rad)) *
        constants::DEG_TO_RAD;
    const double obliquity_rad =
        (23.439 - 0.0000004 * days) * constants::DEG_TO_RAD;
    return {std::cos(longitude_rad),
            std::cos(obliquity_rad) * std::sin(longitude_rad),
            std::sin(obliquity_rad) * std::sin(longitude_rad)};
}

Eigen::Vector3d sun_direction(
    const std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris>& ephem,
    const time::EpochTDB& t) {
    if (!ephem) return analytic_sun_direction(t);
    const auto sun = ephem->getState(ephemeris::CelestialBody::SUN, t);
    const auto earth = ephem->getState(ephemeris::CelestialBody::EARTH, t);
    return (sun.position.to_eigen_si() - earth.position.to_eigen_si())
        .normalized();
}

}  // namespace

PathVisibility OccultationMapper::assess_visibility(
    const OccultationParameters& params, const RightAscension& star_ra,
    const Declination& star_dec,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
    const VisibilityLimits& limits) {
    const Eigen::Vector3d star =
        unit_vector(star_ra.to_rad(), star_dec.to_rad());
    PathVisibility result;
    for (double dt_s = -limits.half_window_s; dt_s <= limits.half_window_s;
         dt_s += limits.step_s) {
        const auto dt = time::TimeDuration::from_seconds(dt_s);
        const auto pt = calculate_geopoint_at_epoch(
            params, star_ra, star_dec, dt, physics::Distance::zero());
        if (!pt) continue;
        const double era_rad = compute_era(time::to_utc(params.t_ca) + dt);
        const Eigen::Vector3d zenith =
            unit_vector(pt->lon.to_rad() + era_rad, pt->lat.to_rad());
        const double star_alt_deg = altitude_deg(zenith, star);
        const double sun_alt_deg =
            altitude_deg(zenith, sun_direction(ephem, params.t_ca + dt));
        if (star_alt_deg < limits.min_star_altitude_deg ||
            sun_alt_deg >= result.darkest_sun_altitude_deg)
            continue;
        result = {sun_alt_deg <= limits.max_sun_altitude_deg, sun_alt_deg,
                  star_alt_deg, *pt};
    }
    return result;
}

std::optional<GeoPoint> OccultationMapper::calculate_geopoint_at_epoch(
    const OccultationParameters& params, const RightAscension& star_ra,
    const Declination& star_dec, const time::TimeDuration& dt_from_ca,
    const physics::Distance& offset_perp) {
    const double vxi = params.dxi_dt.to_ms();
    const double veta = params.deta_dt.to_ms();
    const double dts = dt_from_ca.to_seconds();

    // Posizione dell'asse dell'ombra sul piano fondamentale.
    // Il moto NON e' rettilineo: fermarsi al termine lineare costa 6 km a
    // mezz'ora dal massimo avvicinamento, 25 a un'ora, 101 a due — misurato
    // sull'evento 820987 del 2026-07-27, la cui ombra e' larga 1.25 km. Un
    // osservatore posizionato sugli estremi di una traccia rettilinea manca
    // l'evento.
    double xi_m = params.xi_ca.to_m() + vxi * dts +
                  0.5 * params.d2xi_dt2 * dts * dts +
                  params.d3xi_dt3 * dts * dts * dts / 6.0;
    double eta_m = params.eta_ca.to_m() + veta * dts +
                   0.5 * params.d2eta_dt2 * dts * dts +
                   params.d3eta_dt3 * dts * dts * dts / 6.0;

    // Offset perpendicular to track
    if (offset_perp.to_m() != 0.0) {
        const double v_norm = std::sqrt(vxi * vxi + veta * veta);
        if (v_norm > 0.0) {
            xi_m += offset_perp.to_m() * (-veta / v_norm);
            eta_m += offset_perp.to_m() * (vxi / v_norm);
        }
    }

    // The ellipsoid intersection (and the miss test) is done in
    // project_to_earth.
    const time::EpochUTC t = time::to_utc(params.t_ca) + dt_from_ca;
    // The shadow falls along the APPARENT star direction (see
    // OccultationParameters).
    return project_to_earth(
        physics::Distance::from_m(xi_m), physics::Distance::from_m(eta_m),
        params.has_apparent_star ? params.star_ra_apparent : star_ra,
        params.has_apparent_star ? params.star_dec_apparent : star_dec, t);
}

void OccultationMapper::add_time_marker(OccultationPath& path,
                                        const GeoPoint& pt,
                                        const time::TimeDuration& dt_from_ca,
                                        const time::EpochUTC& tca_utc) {
    // Add time markers every 60 seconds (1 minute)
    double secs = std::round(dt_from_ca.to_seconds());
    if (std::abs(secs) > 1e-3 &&
        static_cast<int>(std::abs(secs) + 0.5) % 60 != 0)
        return;

    time::EpochUTC t = tca_utc + dt_from_ca;
    auto [y, mon, d, frac] = time::mjd_to_calendar(t.mjd());

    int hour = static_cast<size_t>(frac * 24.0) % 24;
    int minute = static_cast<size_t>(frac * 1440.0) % 60;

    std::stringstream ss;
    ss << std::setfill('0') << std::setw(2) << hour << ":" << std::setw(2)
       << minute;
    path.markers.push_back({pt, ss.str()});
}

void OccultationMapper::export_svg(const OccultationPath& path,
                                   const std::string& filename) {
    if (path.center_line.empty()) return;
    std::ofstream ofs(filename);
    ofs << "<svg viewBox=\"0 0 800 600\" xmlns=\"http://www.w3.org/2000/svg\" "
           "style=\"background:#0b0e14\">\n";

    double center_lon =
        path.center_line[path.center_line.size() / 2].lon.to_deg();
    double center_lat =
        path.center_line[path.center_line.size() / 2].lat.to_deg();

    auto to_x = [&](double lon) { return (lon - center_lon) * 50.0 + 400.0; };
    auto to_y = [&](double lat) { return (center_lat - lat) * 50.0 + 300.0; };

    ofs << "  <polyline points=\"";
    for (const auto& pt : path.center_line)
        ofs << to_x(pt.lon.to_deg()) << "," << to_y(pt.lat.to_deg()) << " ";
    ofs << "\" fill=\"none\" stroke=\"#ff4444\" stroke-width=\"2\" />\n";
    ofs << "</svg>\n";
}

void OccultationMapper::export_comparison_svg(const OccultationPath& path1,
                                              const std::string& label1,
                                              const OccultationPath& path2,
                                              const std::string& label2,
                                              const std::string& filename) {
    if (path1.center_line.empty() || path2.center_line.empty()) return;
    std::ofstream ofs(filename);
    ofs << "<svg viewBox=\"0 0 800 800\" xmlns=\"http://www.w3.org/2000/svg\" "
           "style=\"background:#0f172a\">\n";

    double center_lon =
        path2.center_line[path2.center_line.size() / 2].lon.to_deg();
    double center_lat =
        path2.center_line[path2.center_line.size() / 2].lat.to_deg();

    auto to_x = [&](double lon) { return (lon - center_lon) * 40.0 + 400.0; };
    auto to_y = [&](double lat) { return (center_lat - lat) * 40.0 + 400.0; };

    // Graticule
    ofs << "  <g stroke=\"#1e293b\" stroke-width=\"1\">\n";
    for (int i = -10; i <= 10; ++i) {
        ofs << "    <line x1=\"0\" y1=\"" << to_y(center_lat + i)
            << "\" x2=\"800\" y2=\"" << to_y(center_lat + i) << "\"/>\n";
        ofs << "    <line x1=\"" << to_x(center_lon + i) << "\" y1=\"0\" x2=\""
            << to_x(center_lon + i) << "\" y2=\"800\"/>\n";
    }
    ofs << "  </g>\n";

    auto draw_path = [&](const OccultationPath& p, const std::string& color) {
        ofs << "  <path fill=\"" << color << "\" fill-opacity=\"0.15\" d=\"M ";
        for (const auto& pt : p.shadow_north)
            ofs << to_x(pt.lon.to_deg()) << "," << to_y(pt.lat.to_deg()) << " ";
        for (auto it = p.shadow_south.rbegin(); it != p.shadow_south.rend();
             ++it)
            ofs << "L " << to_x(it->lon.to_deg()) << ","
                << to_y(it->lat.to_deg()) << " ";
        ofs << "Z\" />\n";
        ofs << "  <polyline points=\"";
        for (const auto& pt : p.center_line)
            ofs << to_x(pt.lon.to_deg()) << "," << to_y(pt.lat.to_deg()) << " ";
        ofs << "\" fill=\"none\" stroke=\"" << color
            << "\" stroke-width=\"3\" />\n";
    };

    draw_path(path1, "#06b6d4");
    draw_path(path2, "#ef4444");
    ofs << "</svg>\n";
}

std::vector<GeoPoint> OccultationMapper::compute_terminator(
    const time::EpochTDB& t,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem) {
    using namespace constants;
    std::vector<GeoPoint> points;

    // Fallback if ephem is null to avoid crash (though it should be provided)
    auto actual_ephem =
        ephem ? ephem : std::make_shared<ephemeris::PlanetaryEphemeris>();

    // 1. Get Sun position in GCRF
    auto sun_ssb = actual_ephem->getState(ephemeris::CelestialBody::SUN, t);
    auto earth_ssb = actual_ephem->getState(ephemeris::CelestialBody::EARTH, t);
    Eigen::Vector3d s_vec =
        (sun_ssb.position.to_eigen_si() - earth_ssb.position.to_eigen_si())
            .normalized();

    // 2. Earth Rotation Angle (ERA)
    double dut1 = time::get_dut1(t.mjd());
    double mjd_ut1 = t.mjd() + dut1 / constants::SECONDS_PER_DAY;
    double Du = time::mjd_to_jd(mjd_ut1) - 2451545.0;
    double era_rad = std::fmod(
        (0.7790572732640 + 1.00273781191135448 * Du) * constants::TWO_PI,
        constants::TWO_PI);
    if (era_rad < 0) era_rad += constants::TWO_PI;

    // 3. Solve for longitude at each latitude
    double sx = s_vec.x();
    double sy = s_vec.y();
    double sz = s_vec.z();
    double R = std::sqrt(sx * sx + sy * sy);
    double alpha = std::atan2(sy, sx);

    for (int ilat = -90; ilat <= 90; ++ilat) {
        double phi = ilat * constants::DEG_TO_RAD;
        double cos_val = -sz * std::tan(phi) / R;

        if (std::abs(cos_val) <= 1.0) {
            double d_theta = std::acos(cos_val);
            for (double sign : {1.0, -1.0}) {
                double Theta = alpha + sign * d_theta;
                double lon = Theta - era_rad;
                while (lon > PI) lon -= TWO_PI;
                while (lon <= -PI) lon += TWO_PI;
                points.push_back({Angle::from_rad(phi), Angle::from_rad(lon)});
            }
        }
    }
    // Sort points to make a coherent line (Western branch then Eastern)
    std::sort(points.begin(), points.end(),
              [](const GeoPoint& a, const GeoPoint& b) {
                  if (std::abs(a.lon.to_deg() - b.lon.to_deg()) < 0.1)
                      return a.lat.to_deg() < b.lat.to_deg();
                  return a.lon.to_deg() < b.lon.to_deg();
              });

    return points;
}

namespace {

/// Two consecutive track points this far apart in longitude are not joined:
/// the track crossed the antimeridian, or passed near a pole where longitude
/// sweeps half the globe in a few km. Joined, they drew lines across the map.
constexpr double MAX_LON_STEP_DEG = 90.0;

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

std::string svg_xy(const GeoPoint& p) {
    std::ostringstream o;
    o << p.lon.to_deg() * 10.0 << "," << -p.lat.to_deg() * 10.0;
    return o.str();
}

/// Band between two boundaries as quadrilaterals, skipping those that would
/// straddle a longitude jump.
std::string band_path(const std::vector<GeoPoint>& north,
                      const std::vector<GeoPoint>& south) {
    std::string d;
    for (size_t k = 0; k + 1 < north.size() && k + 1 < south.size(); ++k) {
        const bool broken = longitude_jump(north[k], north[k + 1]) ||
                            longitude_jump(south[k], south[k + 1]) ||
                            longitude_jump(north[k], south[k]) ||
                            longitude_jump(north[k + 1], south[k + 1]);
        if (broken) continue;
        d += "M " + svg_xy(north[k]) + " L " + svg_xy(north[k + 1]) + " L " +
             svg_xy(south[k + 1]) + " L " + svg_xy(south[k]) + " Z ";
    }
    return d;
}

}  // namespace

bool OccultationMapper::export_global_svg(
    const std::vector<OccultationPath>& paths,
    const std::vector<std::string>& labels,
    const std::vector<std::string>& colors, const std::string& filename,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem,
    Angle center_lat, Angle center_lon, double zoom) {
    std::ofstream ofs(filename);

    // Dynamic ViewBox
    double vw = 3600.0 / zoom;
    double vh = 1800.0 / zoom;
    // Keep the window inside the map: a track near a pole centred it beyond 90
    // deg.
    const double half_height_deg = vh / 20.0;
    const double lat_deg = std::clamp(
        center_lat.to_deg(), -90.0 + half_height_deg, 90.0 - half_height_deg);
    double vx = center_lon.to_deg() * 10.0 - vw / 2.0;
    double vy = -lat_deg * 10.0 - vh / 2.0;

    // SVG Header
    ofs << "<svg viewBox=\"" << vx << " " << vy << " " << vw << " " << vh
        << "\" xmlns=\"http://www.w3.org/2000/svg\" "
           "style=\"background-color:#f8fafc; font-family: 'Outfit', 'Inter', "
           "sans-serif;\">\n";

    // Defs
    ofs << "  <defs>\n";
    ofs << "    <filter id=\"glow\" x=\"-50%\" y=\"-50%\" width=\"200%\" "
           "height=\"200%\">\n";
    ofs << "      <feGaussianBlur stdDeviation=\"" << 8.0 / zoom
        << "\" result=\"blur\" />\n";
    ofs << "      <feComposite in=\"SourceGraphic\" in2=\"blur\" "
           "operator=\"over\" />\n";
    ofs << "    </filter>\n";

    for (size_t i = 0; i < paths.size(); ++i) {
        std::string color = (i < colors.size()) ? colors[i] : "#ffffff";
        ofs << "    <linearGradient id=\"grad" << i
            << "\" x1=\"0%\" y1=\"0%\" x2=\"100%\" y2=\"0%\">\n";
        ofs << "      <stop offset=\"0%\" stop-color=\"" << color
            << "\" stop-opacity=\"0.05\" />\n";
        ofs << "      <stop offset=\"50%\" stop-color=\"" << color
            << "\" stop-opacity=\"0.2\" />\n";
        ofs << "      <stop offset=\"100%\" stop-color=\"" << color
            << "\" stop-opacity=\"0.05\" />\n";
        ofs << "    </linearGradient>\n";
    }
    ofs << "  </defs>\n";

    auto lon_to_svg = [&](double lon) { return lon * 10.0; };
    auto lat_to_svg = [&](double lat) { return -lat * 10.0; };

    // 1. Sea - Clean Light Blue/Gray
    ofs << "  <rect x=\"-1800\" y=\"-900\" width=\"3600\" height=\"1800\" "
           "fill=\"#f8fafc\" />\n";

    // 2. Graticule
    ofs << "  <g stroke=\"#cbd5e1\" stroke-width=\"" << 0.8 / zoom
        << "\" stroke-dasharray=\"" << 15.0 / zoom << "," << 10.0 / zoom
        << "\" opacity=\"0.6\">\n";
    for (int lat = -90; lat <= 90; lat += 15)
        ofs << "    <line x1=\"-1800\" y1=\"" << lat_to_svg(lat)
            << "\" x2=\"1800\" y2=\"" << lat_to_svg(lat) << "\" />\n";
    for (int lon = -180; lon <= 180; lon += 15)
        ofs << "    <line x1=\"" << lon_to_svg(lon) << "\" y1=\"-900\" x2=\""
            << lon_to_svg(lon) << "\" y2=\"900\" />\n";
    ofs << "  </g>\n";

    // 3. Detailed World Map - Coastlines (Slate-100 fill, slate-400 stroke)
    ofs << "  <g fill=\"#f1f5f9\" stroke=\"#94a3b8\" stroke-width=\""
        << 0.6 / zoom << "\" transform=\"scale(10, -10)\">\n";
    for (const auto& d : WorldMapData::get_coastlines()) {
        ofs << "    <path d=\"" << d << "\" />\n";
    }
    ofs << "  </g>\n";

    // 3.1 Political Boundaries
    ofs << "  <g fill=\"none\" stroke=\"#94a3b8\" stroke-width=\"" << 0.4 / zoom
        << "\" stroke-dasharray=\"" << 2.0 / zoom << "," << 2.0 / zoom
        << "\" transform=\"scale(10, -10)\" opacity=\"0.8\">\n";
    for (const auto& d : WorldMapData::get_borders()) {
        ofs << "    <path d=\"" << d << "\" />\n";
    }
    ofs << "  </g>\n";

    // 3.2 Major Cities
    ofs << "  <g>\n";
    for (const auto& city : WorldMapData::get_major_cities()) {
        double cx = lon_to_svg(city.lon);
        double cy = lat_to_svg(city.lat);
        // Better City markers (Small dot + light glow background for text
        // readability)
        ofs << "    <circle cx=\"" << cx << "\" cy=\"" << cy << "\" r=\""
            << 4.0 / zoom << "\" fill=\"#334155\" opacity=\"0.8\" />\n";
        ofs << "    <text x=\"" << cx + 12.0 / zoom << "\" y=\""
            << cy + 4.0 / zoom << "\" fill=\"#334155\" font-size=\""
            << 18.0 / zoom
            << "\" font-weight=\"600\" opacity=\"0.8\" stroke=\"#ffffff\" "
               "stroke-width=\""
            << 3.0 / zoom << "\" paint-order=\"stroke\">" << city.name
            << "</text>\n";
    }
    ofs << "  </g>\n";

    // 4. Day/Night Terminator
    // Only a single-event map has one instant to draw the terminator for.
    const auto term_pts = (paths.size() == 1 && paths[0].tca)
                              ? compute_terminator(*paths[0].tca, ephem)
                              : std::vector<GeoPoint>{};
    for (const auto& seg : continuous_segments(term_pts)) {
        ofs << "  <polyline points=\"";
        for (const auto& pt : seg) ofs << svg_xy(pt) << " ";
        ofs << "\" fill=\"none\" stroke=\"#facc15\" stroke-width=\""
            << 6.0 / zoom << "\" stroke-dasharray=\"" << 20.0 / zoom << ","
            << 15.0 / zoom << "\" opacity=\"0.6\" />\n";
    }

    // 5. Occultation Paths
    for (size_t i = 0; i < paths.size(); ++i) {
        const auto& p = paths[i];
        std::string color = (i < colors.size()) ? colors[i] : "#ffffff";

        // --- 1-Sigma Uncertainty Region and nominal shadow ---
        if (!p.sigma1_north.empty() &&
            p.sigma1_north.size() == p.sigma1_south.size())
            ofs << "  <path fill=\"" << color << "\" fill-opacity=\"0.12\" d=\""
                << band_path(p.sigma1_north, p.sigma1_south) << "\" />\n";
        if (!p.shadow_north.empty() &&
            p.shadow_north.size() == p.shadow_south.size())
            ofs << "  <path fill=\"url(#grad" << i
                << ")\" fill-opacity=\"0.7\" d=\""
                << band_path(p.shadow_north, p.shadow_south) << "\" />\n";

        auto draw_line = [&](const std::vector<GeoPoint>& pts,
                             const std::string& line_color, double width,
                             double op = 1.0, bool dashed = false) {
            for (const auto& seg : continuous_segments(pts)) {
                ofs << "  <polyline points=\"";
                for (const auto& pt : seg) ofs << svg_xy(pt) << " ";
                ofs << "\" fill=\"none\" stroke=\"" << line_color
                    << "\" stroke-width=\"" << width / zoom
                    << "\" stroke-linecap=\"round\" ";
                if (dashed)
                    ofs << "stroke-dasharray=\"" << 20.0 / zoom << ","
                        << 20.0 / zoom << "\" ";
                ofs << "opacity=\"" << op << "\" />\n";
            }
        };

        draw_line(p.sigma1_north, color, 3, 0.4, true);
        draw_line(p.sigma1_south, color, 3, 0.4, true);
        draw_line(p.shadow_north, color, 6, 0.3);
        draw_line(p.shadow_south, color, 6, 0.3);
        draw_line(p.center_line, color, 5, 1.0);

        for (const auto& m : p.markers) {
            double mx = lon_to_svg(m.point.lon.to_deg());
            double my = lat_to_svg(m.point.lat.to_deg());
            ofs << "  <circle cx=\"" << mx << "\" cy=\"" << my << "\" r=\""
                << 8.0 / zoom << "\" fill=\"" << color << "\" />\n";
            ofs << "  <text x=\"" << mx + 15.0 / zoom << "\" y=\""
                << my + 5.0 / zoom << "\" fill=\"#0f172a\" font-size=\""
                << 25.0 / zoom
                << "\" font-weight=\"bold\" stroke=\"#ffffff\" stroke-width=\""
                << 5.0 / zoom << "\" paint-order=\"stroke\">" << m.label
                << "</text>\n";
        }
    }

    // Header and Legend (Positioned relative to ViewBox)
    double ui_scale = 1.0 / zoom;
    double margin = 50.0 * ui_scale;
    double lx = vx + margin;
    double ly = vy + margin;
    ofs << "  <rect x=\"" << lx << "\" y=\"" << ly << "\" width=\""
        << 850 * ui_scale << "\" height=\"" << 200 * ui_scale << "\" rx=\""
        << 25 * ui_scale
        << "\" fill=\"#ffffff\" fill-opacity=\"0.95\" stroke=\"#cbd5e1\" "
           "stroke-width=\""
        << 2 * ui_scale << "\" />\n";
    ofs << "  <text x=\"" << lx + 40 * ui_scale << "\" y=\""
        << ly + 65 * ui_scale << "\" fill=\"#0f172a\" font-size=\""
        << 65 * ui_scale
        << "\" font-weight=\"900\">ASTDYN PRECISION MAP</text>\n";
    ofs << "  <text x=\"" << lx + 40 * ui_scale << "\" y=\""
        << ly + 130 * ui_scale << "\" fill=\"#0284c7\" font-size=\""
        << 42 * ui_scale << "\">High-Fidelity Multi-Body Dynamics</text>\n";

    for (size_t i = 0; i < paths.size(); ++i) {
        std::string label =
            (i < labels.size()) ? labels[i] : "Path " + std::to_string(i);
        std::string color = (i < colors.size()) ? colors[i] : "#0f172a";
        double y_coord =
            ly + 220 * ui_scale + static_cast<double>(i) * 110.0 * ui_scale;

        ofs << "  <rect x=\"" << lx << "\" y=\"" << y_coord - 30 * ui_scale
            << "\" width=\"" << 45 * ui_scale << "\" height=\"" << 45 * ui_scale
            << "\" rx=\"" << 8 * ui_scale << "\" fill=\"" << color << "\" />\n";
        ofs << "  <text x=\"" << lx + 65 * ui_scale << "\" y=\""
            << y_coord + 10 * ui_scale << "\" fill=\"#0f172a\" font-size=\""
            << 38 * ui_scale << "\">" << label << "</text>\n";

        ofs << "  <rect x=\"" << lx << "\" y=\"" << y_coord + 25 * ui_scale
            << "\" width=\"" << 45 * ui_scale << "\" height=\"" << 15 * ui_scale
            << "\" rx=\"" << 4 * ui_scale << "\" fill=\"" << color
            << "\" fill-opacity=\"0.3\" stroke=\"#0f172a\" stroke-width=\""
            << 1.0 * ui_scale << "\" stroke-dasharray=\"" << 5 * ui_scale << ","
            << 3 * ui_scale << "\" />\n";
        ofs << "  <text x=\"" << lx + 65 * ui_scale << "\" y=\""
            << y_coord + 40 * ui_scale << "\" fill=\"#475569\" font-size=\""
            << 30 * ui_scale << "\">1-sigma Uncertainty Corridor</text>\n";
    }

    ofs << "</svg>\n";
    ofs.close();
    return !ofs.fail();
}

void OccultationMapper::export_kml(const OccultationPath& path,
                                   const std::string& filename) {
    std::ofstream ofs(filename);
    ofs << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
    ofs << "<kml xmlns=\"http://www.opengis.net/kml/2.2\">\n";
    ofs << "<Document>\n";
    ofs << "  <name>Occultation Path</name>\n";

    // Styles
    ofs << "  <Style "
           "id=\"centerLine\"><LineStyle><color>ff0000ff</color><width>4</"
           "width></LineStyle></Style>\n";
    ofs << "  <Style "
           "id=\"shadowLimit\"><LineStyle><color>ffff0000</color><width>2</"
           "width></LineStyle></Style>\n";
    ofs << "  <Style "
           "id=\"sigmaLimit\"><LineStyle><color>ff0000ff</color><width>1</"
           "width><dashArray>5,5</dashArray></LineStyle></Style>\n";
    ofs << "  <Style "
           "id=\"shadowArea\"><PolyStyle><color>40ffffff</color><fill>1</"
           "fill><outline>0</outline></PolyStyle></Style>\n";
    ofs << "  <Style "
           "id=\"sigmaArea\"><PolyStyle><color>200000ff</color><fill>1</"
           "fill><outline>0</outline></PolyStyle></Style>\n";

    // 1. Center Line
    ofs << "  <Placemark><name>Nominal "
           "Center</name><styleUrl>#centerLine</styleUrl>\n";
    ofs << "    <LineString><tessellate>1</tessellate><coordinates>\n";
    for (const auto& pt : path.center_line)
        ofs << std::fixed << std::setprecision(6) << pt.lon.to_deg() << ","
            << pt.lat.to_deg() << ",0 ";
    ofs << "    </coordinates></LineString></Placemark>\n";

    // 2. Shadow Limits and Area
    if (!path.shadow_north.empty()) {
        ofs << "  <Placemark><name>North Shadow "
               "Limit</name><styleUrl>#shadowLimit</styleUrl>\n";
        ofs << "    <LineString><tessellate>1</tessellate><coordinates>\n";
        for (const auto& pt : path.shadow_north)
            ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
        ofs << "    </coordinates></LineString></Placemark>\n";

        ofs << "  <Placemark><name>South Shadow "
               "Limit</name><styleUrl>#shadowLimit</styleUrl>\n";
        ofs << "    <LineString><tessellate>1</tessellate><coordinates>\n";
        for (const auto& pt : path.shadow_south)
            ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
        ofs << "    </coordinates></LineString></Placemark>\n";

        ofs << "  <Placemark><name>Shadow "
               "Path</name><styleUrl>#shadowArea</styleUrl>\n";
        ofs << "    "
               "<Polygon><tessellate>1</"
               "tessellate><outerBoundaryIs><LinearRing><coordinates>\n";
        for (const auto& pt : path.shadow_north)
            ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
        for (auto it = path.shadow_south.rbegin();
             it != path.shadow_south.rend(); ++it)
            ofs << it->lon.to_deg() << "," << it->lat.to_deg() << ",0 ";
        ofs << path.shadow_north[0].lon.to_deg() << ","
            << path.shadow_north[0].lat.to_deg() << ",0 ";
        ofs << "    "
               "</coordinates></LinearRing></outerBoundaryIs></Polygon></"
               "Placemark>\n";
    }

    // 3. Sigma Uncertainty Limits (Outer)
    if (!path.sigma1_north.empty()) {
        ofs << "  <Placemark><name>1-Sigma North "
               "(Uncertainty)</name><styleUrl>#sigmaLimit</styleUrl>\n";
        ofs << "    <LineString><tessellate>1</tessellate><coordinates>\n";
        for (const auto& pt : path.sigma1_north)
            ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
        ofs << "    </coordinates></LineString></Placemark>\n";

        ofs << "  <Placemark><name>1-Sigma South "
               "(Uncertainty)</name><styleUrl>#sigmaLimit</styleUrl>\n";
        ofs << "    <LineString><tessellate>1</tessellate><coordinates>\n";
        for (const auto& pt : path.sigma1_south)
            ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
        ofs << "    </coordinates></LineString></Placemark>\n";

        // Sigma Area (Outer)
        ofs << "  <Placemark><name>1-Sigma "
               "Zone</name><styleUrl>#sigmaArea</styleUrl>\n";
        ofs << "    "
               "<Polygon><tessellate>1</"
               "tessellate><outerBoundaryIs><LinearRing><coordinates>\n";
        for (const auto& pt : path.sigma1_north)
            ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
        for (auto it = path.sigma1_south.rbegin();
             it != path.sigma1_south.rend(); ++it)
            ofs << it->lon.to_deg() << "," << it->lat.to_deg() << ",0 ";
        ofs << path.sigma1_north[0].lon.to_deg() << ","
            << path.sigma1_north[0].lat.to_deg() << ",0 ";
        ofs << "    "
               "</coordinates></LinearRing></outerBoundaryIs></Polygon></"
               "Placemark>\n";
    }

    ofs << "</Document>\n</kml>\n";
}

bool OccultationMapper::export_kml(const std::vector<OccultationPath>& paths,
                                   const std::vector<std::string>& labels,
                                   const std::string& filename) {
    std::ofstream ofs(filename);
    ofs << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
    ofs << "<kml xmlns=\"http://www.opengis.net/kml/2.2\">\n";
    ofs << "<Document>\n";
    ofs << "  <name>Multi-body Occultation System</name>\n";

    // Styles
    ofs << "  <Style "
           "id=\"centerLine\"><LineStyle><color>ff0000ff</color><width>4</"
           "width></LineStyle></Style>\n";
    ofs << "  <Style "
           "id=\"shadowLimit\"><LineStyle><color>ffff0000</color><width>2</"
           "width></LineStyle></Style>\n";
    ofs << "  <Style "
           "id=\"sigmaLimit\"><LineStyle><color>ff0000ff</color><width>1</"
           "width><dashArray>5,5</dashArray></LineStyle></Style>\n";
    ofs << "  <Style "
           "id=\"shadowArea\"><PolyStyle><color>40ffffff</color><fill>1</"
           "fill><outline>0</outline></PolyStyle></Style>\n";
    ofs << "  <Style "
           "id=\"sigmaArea\"><PolyStyle><color>200000ff</color><fill>1</"
           "fill><outline>0</outline></PolyStyle></Style>\n";

    for (size_t i = 0; i < paths.size(); ++i) {
        const auto& path = paths[i];
        std::string label =
            (i < labels.size()) ? labels[i] : "Body " + std::to_string(i);

        ofs << "  <Folder>\n";
        ofs << "    <name>" << label << "</name>\n";

        // 1. Center Line
        ofs << "    <Placemark><name>Center " << label
            << "</name><styleUrl>#centerLine</styleUrl>\n";
        ofs << "      <LineString><tessellate>1</tessellate><coordinates>\n";
        for (const auto& pt : path.center_line)
            ofs << std::fixed << std::setprecision(6) << pt.lon.to_deg() << ","
                << pt.lat.to_deg() << ",0 ";
        ofs << "      </coordinates></LineString></Placemark>\n";

        // 2. Shadow Limits and Area
        if (!path.shadow_north.empty()) {
            ofs << "    <Placemark><name>Shadow " << label
                << "</name><styleUrl>#shadowArea</styleUrl>\n";
            ofs << "      "
                   "<Polygon><tessellate>1</"
                   "tessellate><outerBoundaryIs><LinearRing><coordinates>\n";
            for (const auto& pt : path.shadow_north)
                ofs << pt.lon.to_deg() << "," << pt.lat.to_deg() << ",0 ";
            for (auto it = path.shadow_south.rbegin();
                 it != path.shadow_south.rend(); ++it)
                ofs << it->lon.to_deg() << "," << it->lat.to_deg() << ",0 ";
            if (!path.shadow_north.empty())
                ofs << path.shadow_north[0].lon.to_deg() << ","
                    << path.shadow_north[0].lat.to_deg() << ",0 ";
            ofs << "      "
                   "</coordinates></LinearRing></outerBoundaryIs></Polygon></"
                   "Placemark>\n";
        }

        ofs << "  </Folder>\n";
    }

    ofs << "</Document>\n</kml>\n";
    ofs.close();
    return !ofs.fail();
}

}  // namespace astdyn::astrometry

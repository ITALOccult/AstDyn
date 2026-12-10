/**
 * @file ObservatoryDatabase.cpp
 * @brief Implementation of observatory database
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/observations/DefaultObservatories.hpp"
#include "astdyn/observations/ObservatoryConstants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/time/TimeScale.hpp"
#include <fstream>
#include <sstream>
#include <cmath>
#include <iomanip>

namespace astdyn {
namespace observations {

using obscodes::WGS84_A;
using obscodes::WGS84_F;

/// Geocentric site position straight from the MPC parallax constants.
///
/// rho*cos(phi') and rho*sin(phi') are already geocentric, in equatorial
/// radii. Turning them into a latitude and feeding it to the geodetic
/// conversion applied the flattening a second time: ~0.16 deg of latitude at
/// +-30 deg, ~18 km of site, ~15 mas on a main-belt asteroid with the sign of
/// the hemisphere -- measured on the AstDyS residuals of (3830).
static math::Vector3<core::ITRF, physics::Distance>
position_from_parallax_constants(double longitude_rad, double rho_cos_phi,
                                 double rho_sin_phi) {
    return math::Vector3<core::ITRF, physics::Distance>::from_si(
        WGS84_A * rho_cos_phi * std::cos(longitude_rad),
        WGS84_A * rho_cos_phi * std::sin(longitude_rad), WGS84_A * rho_sin_phi);
}

/// Latitude and altitude from the parallax constants, taking h ~ 0:
/// rho sin phi' = (1 - f) sin phi + h/a, rho cos phi' ~ cos phi + h/a cos phi.
static void set_site_from_parallax(Observatory& obs) {
    const double rho = std::sqrt(obs.rho_cos_phi * obs.rho_cos_phi +
                                 obs.rho_sin_phi * obs.rho_sin_phi);
    obs.latitude = std::atan2(obs.rho_sin_phi, obs.rho_cos_phi);
    obs.altitude = (rho - 1.0) * WGS84_A;  // meters
}

/// @p name without leading and trailing blanks.
static std::string trimmed(std::string name) {
    name.erase(0, name.find_first_not_of(" \t"));
    name.erase(name.find_last_not_of(" \t") + 1);
    return name;
}

/// Code, longitude, parallax constants and name of one ObsCodes.txt line.
static Observatory read_mpc_columns(const std::string& line) {
    using namespace obscodes;
    Observatory obs;
    obs.code = line.substr(0, CODE_LENGTH);
    obs.longitude =
        std::stod(line.substr(LONGITUDE_START, LONGITUDE_WIDTH)) *
        constants::DEG_TO_RAD;
    obs.rho_cos_phi = std::stod(line.substr(RHO_COS_START, RHO_COS_WIDTH));
    obs.rho_sin_phi = std::stod(line.substr(RHO_SIN_START, RHO_SIN_WIDTH));
    if (line.length() > NAME_START) obs.name = trimmed(line.substr(NAME_START));
    return obs;
}

/// Observatory of one ObsCodes.txt line; nothing for comments, short or
/// malformed lines (unreadable numbers), which the MPC file may contain.
static std::optional<Observatory> parse_mpc_line(const std::string& line) {
    if (line.empty() || line[0] == '#') return std::nullopt;
    if (line.length() < obscodes::MIN_LINE_LENGTH) return std::nullopt;
    try {
        Observatory obs = read_mpc_columns(line);
        set_site_from_parallax(obs);
        obs.position = position_from_parallax_constants(
            obs.longitude, obs.rho_cos_phi, obs.rho_sin_phi);
        return obs;
    } catch (const std::logic_error&) {
        return std::nullopt;  // std::stod: not a number or out of range
    }
}

// ============================================================================
// Observatory Methods
// ============================================================================

void Observatory::computeGeocentricPosition() {
    position = geodeticToGeocentric(longitude, latitude, altitude);
    computeParallaxConstants(latitude, altitude, rho_cos_phi, rho_sin_phi);
}

math::Vector3<core::GCRF, physics::Distance> Observatory::getPositionGCRF(
    time::EpochUTC t) const {
    // Full IAU chain, not the Earth Rotation Angle alone: without precession-
    // nutation the site is rotated about the CIP of J2000 instead of today's,
    // ~0.0025 rad apart in 2026 -- 15 km of site position, ~10 mas on a
    // main-belt asteroid, with opposite sign in the two hemispheres. That is
    // how it showed up against the AstDyS residuals of (3830).
    const Eigen::Vector3d pos_itrf(position.x_si(), position.y_si(),
                                   position.z_si());
    const auto itrf_from_gcrf =
        coordinates::gcrf_to_itrf(time::to_tt(t), time::to_ut1(t));
    const Eigen::Vector3d pos_gcrf =
        itrf_from_gcrf.matrix().transpose() * pos_itrf;
    return math::Vector3<core::GCRF, physics::Distance>::from_si(
        pos_gcrf.x(), pos_gcrf.y(), pos_gcrf.z());
}

// ============================================================================
// ObservatoryDatabase Methods
// ============================================================================

ObservatoryDatabase& ObservatoryDatabase::getInstance() {
    static ObservatoryDatabase instance;
    return instance;
}

size_t ObservatoryDatabase::loadFromMPCFile(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open observatory file: " + filepath);
    }
    size_t count = 0;
    std::string line;
    while (std::getline(file, line)) {
        const auto obs = parse_mpc_line(line);
        if (!obs) continue;
        addObservatory(*obs);
        count++;
    }
    return count;
}

void ObservatoryDatabase::loadDefaultObservatories() {
    for (const auto& def : DEFAULT_OBSERVATORIES) {
        Observatory obs;
        obs.code = def.code;
        obs.name = def.name;
        obs.longitude = def.lon_deg * constants::DEG_TO_RAD;
        obs.rho_cos_phi = def.rho_cos;
        obs.rho_sin_phi = def.rho_sin;
        // Geocenter and space-based entries keep latitude/altitude zero
        if (obs.rho_cos_phi != 0.0 || obs.rho_sin_phi != 0.0)
            set_site_from_parallax(obs);
        obs.position = position_from_parallax_constants(
            obs.longitude, obs.rho_cos_phi, obs.rho_sin_phi);
        addObservatory(obs);
    }
}

std::optional<Observatory> ObservatoryDatabase::getObservatory(
    const std::string& code) const {
    auto it = observatories_.find(code);
    if (it != observatories_.end()) {
        return it->second;
    }
    return std::nullopt;
}

bool ObservatoryDatabase::hasObservatory(const std::string& code) const {
    return observatories_.find(code) != observatories_.end();
}

void ObservatoryDatabase::addObservatory(const Observatory& obs) {
    observatories_[obs.code] = obs;
}

std::vector<std::string> ObservatoryDatabase::getAllCodes() const {
    std::vector<std::string> codes;
    codes.reserve(observatories_.size());
    for (const auto& pair : observatories_) {
        codes.push_back(pair.first);
    }
    return codes;
}

// ============================================================================
// Coordinate Conversion Functions
// ============================================================================

math::Vector3<core::ITRF, physics::Distance> geodeticToGeocentric(
    double lon_geodetic, double lat_geodetic, double alt_meters) {
    constexpr double a = WGS84_A;
    constexpr double f = WGS84_F;
    constexpr double e2 = 2.0 * f - f * f;

    const double sin_lat = std::sin(lat_geodetic);
    const double cos_lat = std::cos(lat_geodetic);
    const double sin_lon = std::sin(lon_geodetic);
    const double cos_lon = std::cos(lon_geodetic);

    const double N = a / std::sqrt(1.0 - e2 * sin_lat * sin_lat);

    const double x = (N + alt_meters) * cos_lat * cos_lon;
    const double y = (N + alt_meters) * cos_lat * sin_lon;
    const double z = (N * (1.0 - e2) + alt_meters) * sin_lat;

    return math::Vector3<core::ITRF, physics::Distance>::from_si(x, y, z);
}

void computeParallaxConstants(double lat_geodetic, double alt_meters,
                              double& rho_cos_phi, double& rho_sin_phi) {
    // WGS84 parameters
    double f = WGS84_F;

    double sin_lat = std::sin(lat_geodetic);
    double cos_lat = std::cos(lat_geodetic);

    // Height above ellipsoid in units of Earth radii
    double h_earth_radii = alt_meters / WGS84_A;

    // Geocentric latitude (phi prime)
    double tan_phi_prime = (1.0 - f) * (1.0 - f) * std::tan(lat_geodetic);
    double phi_prime = std::atan(tan_phi_prime);

    // Parallax constants (dimensionless, relative to Earth radius)
    double sin_phi_prime = std::sin(phi_prime);
    double cos_phi_prime = std::cos(phi_prime);

    rho_sin_phi = sin_phi_prime + h_earth_radii * sin_lat;
    rho_cos_phi = cos_phi_prime + h_earth_radii * cos_lat;
}

}  // namespace observations
}  // namespace astdyn

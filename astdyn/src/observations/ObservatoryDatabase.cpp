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
#include "astdyn/math/CosSin.hpp"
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
    return core::process_wide<ObservatoryDatabase>();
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

std::optional<Observatory> ObservatoryTable::getObservatory(
    const std::string& code) const {
    auto it = observatories_.find(code);
    if (it != observatories_.end()) {
        return it->second;
    }
    return std::nullopt;
}

bool ObservatoryTable::hasObservatory(const std::string& code) const {
    return observatories_.find(code) != observatories_.end();
}

void ObservatoryTable::addObservatory(const Observatory& obs) {
    observatories_[obs.code] = obs;
}

std::vector<std::string> ObservatoryTable::getAllCodes() const {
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
    constexpr double e2 = 2.0 * WGS84_F - WGS84_F * WGS84_F;
    const auto lat = math::cos_sin(lat_geodetic);
    const auto lon = math::cos_sin(lon_geodetic);
    const double N = WGS84_A / std::sqrt(1.0 - e2 * lat.sin * lat.sin);
    return math::Vector3<core::ITRF, physics::Distance>::from_si(
        (N + alt_meters) * lat.cos * lon.cos,
        (N + alt_meters) * lat.cos * lon.sin,
        (N * (1.0 - e2) + alt_meters) * lat.sin);
}

void computeParallaxConstants(double lat_geodetic, double alt_meters,
                              double& rho_cos_phi, double& rho_sin_phi) {
    const double h_earth_radii = alt_meters / WGS84_A;
    // Geocentric latitude (phi prime)
    const double phi_prime =
        std::atan((1.0 - WGS84_F) * (1.0 - WGS84_F) * std::tan(lat_geodetic));
    // Dimensionless, relative to the Earth radius
    rho_sin_phi = std::sin(phi_prime) + h_earth_radii * std::sin(lat_geodetic);
    rho_cos_phi = std::cos(phi_prime) + h_earth_radii * std::cos(lat_geodetic);
}

}  // namespace observations
}  // namespace astdyn

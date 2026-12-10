/**
 * @file OrbFitAPI.cpp
 * @brief Implementation of OrbFitAPI
 * @author ITALOccult AstDyn Team
 * @date 2025-12-13
 */

#include "astdyn/orbit_determination/OrbFitAPI.hpp"

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/Enums.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/observations/RWOReader.hpp"

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string_view>

namespace astdyn::orbit_determination {

namespace {

using KeplerianGcrf = types::OrbitalState<core::GCRF, types::KeplerianTag>;

/// .eq1 keywords: "EQU a h k p q lambda[deg]" and "MJD epoch[TDB]".
constexpr std::string_view ELEMENTS_KEYWORD = "EQU";
constexpr std::string_view EPOCH_KEYWORD = "MJD";
constexpr std::size_t KEYWORD_LENGTH = ELEMENTS_KEYWORD.size();
constexpr char COMMENT_MARK = '!';

std::string ltrim(const std::string& s) {
    size_t start = s.find_first_not_of(" \t");
    return (start == std::string::npos) ? "" : s.substr(start);
}

struct Eq1Reading {
    propagation::EquinoctialElements elements;
    bool has_elements = false;
    bool has_epoch = false;
};

void read_eq1_line(const std::string& trimmed, Eq1Reading& reading) {
    const std::string keyword = trimmed.substr(0, KEYWORD_LENGTH);
    auto& equ = reading.elements;
    if (keyword == ELEMENTS_KEYWORD) {
        std::istringstream values(trimmed.substr(KEYWORD_LENGTH));
        values >> equ.a >> equ.h >> equ.k >> equ.p >> equ.q >> equ.lambda;
        equ.lambda *= constants::DEG_TO_RAD;
        reading.has_elements = true;
    } else if (keyword == EPOCH_KEYWORD) {
        std::istringstream values(trimmed.substr(KEYWORD_LENGTH));
        double mjd_val;
        values >> mjd_val;
        equ.epoch = time::EpochTDB::from_mjd(mjd_val);
        reading.has_epoch = true;
    }
}

Eq1Reading read_eq1(std::istream& file) {
    Eq1Reading reading;
    reading.elements.epoch = time::EpochTDB::from_mjd(0.0);
    std::string line;
    while (!(reading.has_elements && reading.has_epoch) &&
           std::getline(file, line)) {
        const std::string trimmed = ltrim(line);
        if (!trimmed.empty() && trimmed[0] != COMMENT_MARK)
            read_eq1_line(trimmed, reading);
    }
    return reading;
}

/// The ecliptic Cartesian state @p ecliptic rotated to the equator (GCRF).
propagation::CartesianElements equatorial(
    const propagation::CartesianElements& ecliptic) {
    const auto rotation = coordinates::ReferenceFrame::ecliptic_to_j2000();
    // Evaluated here: to_eigen_si() returns a temporary, and an `auto`
    // product would keep a dangling reference to it.
    const Eigen::Vector3d pos_m = rotation * ecliptic.position.to_eigen_si();
    const Eigen::Vector3d vel_m_s = rotation * ecliptic.velocity.to_eigen_si();
    propagation::CartesianElements result;
    result.epoch = ecliptic.epoch;
    result.position = math::Vector3<core::GCRF, physics::Distance>::from_si(
        pos_m.x(), pos_m.y(), pos_m.z());
    result.velocity = math::Vector3<core::GCRF, physics::Velocity>::from_si(
        vel_m_s.x(), vel_m_s.y(), vel_m_s.z());
    // CartesianElements wants GM in m^3/s^2, KeplerianElements has AU^3/d^2.
    result.gravitational_parameter = ecliptic.gravitational_parameter;
    return result;
}

void report(const OrbFitRequest& request, const std::string& message) {
    if (request.is_verbose) std::cout << message;
}

void configure_engine(AstDynEngine& engine, const OrbFitRequest& request) {
    if (!request.config_file.empty()) engine.load_config(request.config_file);
    auto config = engine.config();
    config.propagator_settings.include_planets = true;
    config.verbose = request.is_verbose;
    if (!request.de441_path.empty()) {
        config.ephemeris_type = EphemerisType::DE441;
        config.ephemeris_file = request.de441_path;
    }
    engine.set_config(config);
}

physics::KeplerianStateTyped<core::ECLIPJ2000> ecliptic_orbit(
    const propagation::EquinoctialElements& equ) {
    const auto kep = propagation::equinoctial_to_keplerian(equ);
    return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        equ.epoch,
        {kep.semi_major_axis, kep.eccentricity,
         kep.inclination * constants::RAD_TO_DEG,
         kep.longitude_ascending_node * constants::RAD_TO_DEG,
         kep.argument_perihelion * constants::RAD_TO_DEG,
         kep.mean_anomaly * constants::RAD_TO_DEG},
        physics::GravitationalParameter::sun());
}

KeplerianGcrf fitted_elements(const OrbitDeterminationResult& fit) {
    return KeplerianGcrf(std::array<double, STATE_SIZE>{
        fit.orbit.a.to_au(), fit.orbit.e, fit.orbit.i.to_rad(),
        fit.orbit.node.to_rad(), fit.orbit.omega.to_rad(),
        fit.orbit.M.to_rad()});
}

OrbFitResult result_of(const OrbitDeterminationResult& fit,
                       const KeplerianGcrf& initial_state) {
    OrbFitResult result;
    result.success = true;
    result.converged = fit.converged;
    result.fitted_state = fitted_elements(fit);
    result.rms_ra =
        core::MilliArcSecond(fit.rms_ra * constants::MAS_PER_ARCSEC);
    result.rms_dec =
        core::MilliArcSecond(fit.rms_dec * constants::MAS_PER_ARCSEC);
    result.num_observations = fit.num_observations;
    result.num_outliers = fit.num_rejected;
    result.iterations = fit.num_iterations;
    result.delta_a_km =
        std::abs(fit.orbit.a.to_au() - initial_state.a()) * constants::AU;
    result.delta_e = std::abs(fit.orbit.e - initial_state.e());
    return result;
}

OrbFitResult fit_from_files(const OrbFitRequest& request) {
    report(request,
           "[OrbFitAPI] Loading elements from " + request.eq1_file + "...\n");
    const auto equ = OrbFitAPI::parse_eq1(request.eq1_file);
    const auto initial_state = OrbFitAPI::prepare_initial_state(equ);
    const auto obs_list = observations::RWOReader::readFile(request.rwo_file);
    report(request,
           "   Loaded " + std::to_string(obs_list.size()) + " observations\n");
    AstDynEngine engine;
    configure_engine(engine, request);
    for (const auto& obs : obs_list) engine.add_observation(obs);
    engine.set_initial_orbit(ecliptic_orbit(equ));
    return result_of(engine.fit_orbit(), initial_state);
}

}  // namespace

propagation::EquinoctialElements OrbFitAPI::parse_eq1(
    const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open())
        throw std::runtime_error("Cannot open file: " + filepath);
    Eq1Reading reading = read_eq1(file);
    if (!reading.has_elements || !reading.has_epoch)
        throw std::runtime_error(
            "Could not parse equinoctial elements from file: " + filepath);
    reading.elements.gravitational_parameter = constants::GMS;
    return reading.elements;
}

types::OrbitalState<core::GCRF, types::KeplerianTag>
OrbFitAPI::prepare_initial_state(
    const propagation::EquinoctialElements& mean_equ) {
    const auto kep_ecl = propagation::equinoctial_to_keplerian(mean_equ);
    const auto cart_eq =
        equatorial(propagation::keplerian_to_cartesian(kep_ecl));
    const auto kep_eq = propagation::cartesian_to_keplerian(cart_eq);
    return KeplerianGcrf(std::array<double, STATE_SIZE>{
        kep_eq.semi_major_axis, kep_eq.eccentricity, kep_eq.inclination,
        kep_eq.longitude_ascending_node, kep_eq.argument_perihelion,
        kep_eq.mean_anomaly});
}

OrbFitResult OrbFitAPI::run_fit(const OrbFitRequest& request) {
    try {
        return fit_from_files(request);
    } catch (const std::exception& e) {
        OrbFitResult failure;
        failure.message = e.what();
        return failure;
    }
}

}  // namespace astdyn::orbit_determination

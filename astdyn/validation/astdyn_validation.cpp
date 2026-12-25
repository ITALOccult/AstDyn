/**
 * @file astdyn_validation.cpp
 * @brief Computes, with the library only, the quantities that
 *        run_validation.py compares with JPL Horizons and with OWC.
 *
 * Commands:
 * - propagate <number> <orbit> <mjd_tdb>...: heliocentric ecliptic
 *   position, AU.
 * - astrometric <number> <orbit> <mjd_tt>...: geocentric astrometric
 *   RA/Dec, deg.
 * - event <number> <orbit> <catalog.db> <gaia_id> <start_mjd> <end_mjd>
 *   <covariance.eq1>
 *
 * <orbit> is an AstDyS .eq1 file or "state:MJD_TDB,x,y,z,vx,vy,vz" (AU,
 * AU/day, heliocentric ecliptic J2000). Ephemerides: ASTDYN_EPHEMERIS_PATH
 * (DE440) and ASTDYN_ASTEROID_SPK (sb441-n16). The force model is the
 * default of the IOccultCalc application.
 */
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/astrometry/OccultationLogic.hpp>
#include <astdyn/catalog/GaiaDR3Catalog.hpp>
#include <astdyn/coordinates/EquinoctialElements.hpp>
#include <astdyn/io/CovarianceIO.hpp>
#include <astdyn/io/PathUtils.hpp>
#include <astdyn/io/parsers/OrbFitEQ1Parser.hpp>
#include <astdyn/propagation/OrbitalElements.hpp>
#include <astdyn/time/TimeScale.hpp>

#include "ValidationConstants.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace astdyn;
using EclipticElements = physics::KeplerianStateTyped<core::ECLIPJ2000>;
using EclipticState = physics::CartesianStateTyped<core::ECLIPJ2000>;

namespace {

using io::required_environment;
namespace settings = validation_settings;

// Same force model as the application default: DE440 planets and Moon, the 16
// sb441 asteroids (the target excluded, it must not attract itself), GR, J2 of
// Earth and Sun.
AstDynConfig application_default_config(int asteroid_number) {
    AstDynConfig config;
    config.verbose = false;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = required_environment("ASTDYN_EPHEMERIS_PATH");
    config.integrator_type = IntegratorType::RKF78;
    config.initial_step_size = settings::INITIAL_STEP_DAYS;
    config.tolerance = settings::INTEGRATION_TOLERANCE;
    auto& forces = config.propagator_settings;
    forces.include_planets = forces.include_moon = forces.include_relativity =
        true;
    forces.include_asteroids = forces.use_default_asteroid_set = true;
    forces.include_earth_j2 = forces.include_sun_j2 = true;
    forces.asteroid_ephemeris_file =
        required_environment("ASTDYN_ASTEROID_SPK");
    forces.exclude_asteroids_list = {asteroid_number};
    return config;
}

EclipticElements orbit_from_state(const std::string& text) {
    std::vector<double> values;
    std::stringstream stream(text.substr(text.find(':') + 1));
    for (std::string field; std::getline(stream, field, ',');)
        values.push_back(std::stod(field));
    if (values.size() != STATE_SIZE + 1)
        throw std::runtime_error("state: needs MJD and six components");
    Eigen::VectorXd state_au_day(STATE_SIZE);
    for (int i = 0; i < STATE_SIZE; ++i) state_au_day[i] = values[i + 1];
    const auto epoch = time::EpochTDB::from_mjd(values[0]);
    return propagation::cartesian_to_keplerian<core::ECLIPJ2000>(
        EclipticState::from_au_aud(epoch, state_au_day));
}

EclipticElements orbit_from_eq1(const std::string& path) {
    const auto elements = io::parsers::OrbFitEQ1Parser().parse(path);
    return EclipticElements::from_traditional(
        elements.epoch, {elements.semi_major_axis, elements.eccentricity,
                         elements.inclination * constants::RAD_TO_DEG,
                         elements.longitude_asc_node * constants::RAD_TO_DEG,
                         elements.argument_perihelion * constants::RAD_TO_DEG,
                         elements.mean_anomaly * constants::RAD_TO_DEG});
}

EclipticElements read_orbit(const std::string& orbit) {
    return orbit.starts_with("state:") ? orbit_from_state(orbit)
                                       : orbit_from_eq1(orbit);
}

void print_positions(AstDynEngine& engine,
                     const std::vector<double>& epochs_mjd_tdb) {
    for (const double mjd_tdb : epochs_mjd_tdb) {
        const auto elements =
            engine.propagate_to(time::EpochTDB::from_mjd(mjd_tdb));
        const Eigen::Vector3d position_m =
            propagation::keplerian_to_cartesian(elements)
                .position.to_eigen_si();
        const Eigen::Vector3d position_au =
            position_m / (constants::AU * constants::METERS_PER_KM);
        std::printf("%.6f %.15e %.15e %.15e\n", mjd_tdb, position_au.x(),
                    position_au.y(), position_au.z());
    }
}

// Astrometric place, as Horizons QUANTITIES=1: no annual aberration, no light
// deflection.
void print_astrometric_places(AstDynEngine& engine,
                              const std::vector<double>& epochs_mjd_tt) {
    AstDynConfig config = engine.config();
    config.aberrazione_differenziale = false;
    config.deflessione_relativistica = false;
    engine.set_config(config);
    for (const double mjd_tt : epochs_mjd_tt) {
        const auto epoch = time::EpochTDB::from_mjd(time::tt_to_tdb(mjd_tt));
        const auto place = engine.compute_asteroid_apparent_place(epoch, "500");
        std::printf("%.6f %.12f %.12f %.12f\n", mjd_tt, place.ra.to_deg(),
                    place.dec.to_deg(), place.dist.to_au());
    }
}

struct InitialCovariance {
    Matrix6d covariance_au_day;
    EclipticState state;
};

/// The equinoctial elements of @p orbit, in SI units.
template <typename Orbit>
coordinates::EquinoctialElements equinoctial_of(const Orbit& orbit) {
    return coordinates::EquinoctialElements(
        coordinates::EquinoctialElementValues{
            orbit.elements(0), orbit.elements(1), orbit.elements(2),
            orbit.elements(EQUINOCTIAL_P_INDEX),
            orbit.elements(EQUINOCTIAL_Q_INDEX),
            orbit.elements(MEAN_LONGITUDE_INDEX)});
}

Eigen::VectorXd state_in_au_day(const coordinates::CartesianState& state_km) {
    Eigen::VectorXd state(STATE_SIZE);
    state << state_km.position() / constants::AU,
        state_km.velocity() * constants::SECONDS_PER_DAY / constants::AU;
    return state;
}

// The .eq1 covariance is in equinoctial elements: through the Jacobian to the
// Cartesian state, then from km and km/s to AU and AU/day, as the application
// does.
InitialCovariance astdys_covariance(const std::string& eq1_path) {
    auto orbit = io::CovarianceIO::read_eq1(eq1_path);
    io::CovarianceIO::to_si(orbit);
    const auto equinoctial = equinoctial_of(orbit);
    const Matrix6d jacobian = equinoctial.jacobian_to_cartesian();
    Vector6d km_to_au_day;
    km_to_au_day << Eigen::Vector3d::Constant(1.0 / constants::AU),
        Eigen::Vector3d::Constant(constants::SECONDS_PER_DAY / constants::AU);
    const auto epoch =
        time::EpochTDB::from_mjd(time::tt_to_tdb(orbit.epoch_mjd_tt));
    return {km_to_au_day.asDiagonal() * jacobian * orbit.covariance *
                jacobian.transpose() * km_to_au_day.asDiagonal(),
            EclipticState::from_au_aud(
                epoch, state_in_au_day(equinoctial.to_cartesian()))};
}

struct EventRequest {
    std::string catalog_path;
    std::int64_t gaia_source_id = 0;
    double start_mjd_tdb = 0.0;
    double end_mjd_tdb = 0.0;
    std::string covariance_eq1_path;
};

// The comparison is about geometry: the observing-condition filters are
// switched off, as in the quality-control campaign (the Sun and altitude limits
// only act through filter_daylight). With them, the Moon (full on 2026-12-24)
// excludes the (420248) event.
astrometry::OccultationConfig geometry_only_config() {
    astrometry::OccultationConfig config;
    config.filter_daylight = false;
    config.min_moon_dist = 0.0;
    config.min_sun_altitude = settings::ANY_ALTITUDE_DEG;
    config.min_object_altitude = settings::ANY_ALTITUDE_DEG;
    return config;
}

void open_star_catalog(const std::string& sqlite_path) {
    catalog::GaiaDR3Catalog::initialize(
        R"({"catalog_type":"sqlite_dr3","sqlite_file_path":")" + sqlite_path +
        "\"}");
}

void print_event_line(const astrometry::OccultationParameters& event) {
    std::printf("event %.9f %.4f %.5f %.3f\n", event.t_ca.mjd(),
                event.impact_parameter.to_km(), event.shadow_velocity.to_km_s(),
                event.cross_track_uncertainty.to_km());
}

void print_event(AstDynEngine& engine, const EclipticElements& orbit,
                 const EventRequest& request) {
    open_star_catalog(request.catalog_path);
    auto candidates = astrometry::OccultationLogic::find_occultations(
        {"target", orbit, time::EpochTDB::from_mjd(request.start_mjd_tdb),
         time::EpochTDB::from_mjd(request.end_mjd_tdb), geometry_only_config(),
         nullptr},
        engine);
    const auto covariance = astdys_covariance(request.covariance_eq1_path);
    for (auto& candidate : candidates) {
        if (candidate.star.source_id != request.gaia_source_id) continue;
        astrometry::OccultationLogic::apply_uncertainty(
            candidate.params,
            {candidate.star, covariance.covariance_au_day, covariance.state},
            engine);
        print_event_line(candidate.params);
        return;
    }
    throw std::runtime_error(
        "no occultation of the requested star in the window");
}

std::vector<double> numbers_from(char** arguments, int count) {
    std::vector<double> numbers;
    for (int i = 0; i < count; ++i) numbers.push_back(std::stod(arguments[i]));
    return numbers;
}

EventRequest event_request_from(char** arguments) {
    return {arguments[0], std::stoll(arguments[1]),
            std::stod(arguments[settings::EVENT_START_VALUE]),
            std::stod(arguments[settings::EVENT_END_VALUE]),
            arguments[settings::EVENT_COVARIANCE_VALUE]};
}

/// Prints the quantities the command asks for; 0 on success.
int printed_quantities_exit_code(int argc, char** argv) {
    if (argc < settings::MIN_ARGUMENTS)
        throw std::runtime_error(
            "usage: astdyn_validation propagate|astrometric|event <number> "
            "<orbit> ...");
    const std::string command = argv[settings::COMMAND_ARGUMENT];
    const auto orbit = read_orbit(argv[settings::ORBIT_ARGUMENT]);
    AstDynEngine engine(
        application_default_config(std::stoi(argv[settings::NUMBER_ARGUMENT])));
    engine.set_initial_orbit(orbit);
    char** values = argv + settings::FIRST_VALUE_ARGUMENT;
    const int value_count = argc - settings::FIRST_VALUE_ARGUMENT;
    if (command == "propagate")
        print_positions(engine, numbers_from(values, value_count));
    else if (command == "astrometric")
        print_astrometric_places(engine, numbers_from(values, value_count));
    else if (command == "event" && argc == settings::EVENT_ARGUMENTS)
        print_event(engine, orbit, event_request_from(values));
    else
        throw std::runtime_error("unknown command or wrong arguments: " +
                                 command);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        return printed_quantities_exit_code(argc, argv);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "astdyn_validation: %s\n", error.what());
        return 1;
    }
}

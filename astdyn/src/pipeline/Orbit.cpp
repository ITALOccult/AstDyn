#include "astdyn/pipeline/Orbit.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/observations/GaiaSSOReader.hpp"
#include "astdyn/observations/RWOReader.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace astdyn::pipeline {

namespace {

constexpr double kAuKm = 149597870.700;

std::vector<observations::OpticalObservation> read_fit_observations(
    const std::string& rwo_file) {
    auto observations = observations::RWOReader::readFile(rwo_file);
    // Gaia astrometry is in neither MPC nor AstDyS: without it the orbit of
    // (3830) stayed 70-85 km away from JPL's, which uses it.
    const std::filesystem::path rwo_path(rwo_file);
    const auto gaia_csv =
        (rwo_path.parent_path() / (rwo_path.stem().string() + "_gaia_fpr.csv"))
            .string();
    if (std::filesystem::exists(gaia_csv)) {
        auto gaia = observations::read_gaia_sso_csv(gaia_csv);
        std::cout << "[fit] " << rwo_path.stem().string() << ": " << gaia.size()
                  << " osservazioni Gaia FPR da " << gaia_csv << "\n";
        observations.insert(observations.end(), gaia.begin(), gaia.end());
    }
    return observations;
}

std::optional<astdyn::Matrix6d> fit_covariance(
    const OrbitDeterminationResult& outcome) {
    if (outcome.covariance.rows() != 6 || outcome.covariance.cols() != 6)
        return std::nullopt;
    astdyn::Matrix6d covariance;
    for (int row = 0; row < 6; ++row)
        for (int column = 0; column < 6; ++column)
            covariance(row, column) = outcome.covariance(row, column);
    return covariance;
}

void report_fit(const std::string& name,
                const OrbitDeterminationResult& outcome, bool has_covariance) {
    std::cout << "[fit] " << name << ": orbita raffinata su "
              << outcome.num_observations << " osservazioni, RMS "
              << outcome.rms_total_arcsec << " arcsec (" << outcome.num_rejected
              << " scartate, " << outcome.num_iterations << " iterazioni, "
              << outcome.exit_reason << ")"
              << (has_covariance ? ", covarianza dal fit" : "") << "\n";
}

}  // namespace

astdyn::Matrix6d eq1_cartesian_covariance(io::AstDysOrbit orbit) {
    io::CovarianceIO::to_si(orbit);
    coordinates::EquinoctialElements equinoctial(
        orbit.elements(0), orbit.elements(1), orbit.elements(2),
        orbit.elements(3), orbit.elements(4), orbit.elements(5));
    const astdyn::Matrix6d jacobian = equinoctial.jacobian_to_cartesian();
    const astdyn::Matrix6d covariance_km =
        jacobian * orbit.covariance * jacobian.transpose();
    Eigen::Matrix<double, 6, 1> scale;
    scale << 1.0 / kAuKm, 1.0 / kAuKm, 1.0 / kAuKm,
        constants::SECONDS_PER_DAY / kAuKm, constants::SECONDS_PER_DAY / kAuKm,
        constants::SECONDS_PER_DAY / kAuKm;
    return scale.asDiagonal() * covariance_km * scale.asDiagonal();
}

LoadedOrbit load_orbit_eq1(const std::string& path) {
    const auto orbit = io::CovarianceIO::read_eq1(io::expand_home(path));
    const auto epoch =
        time::to_tdb(time::EpochTT::from_mjd(orbit.epoch_mjd_tt));
    LoadedOrbit loaded;
    // read_eq1 gives a in AU and lambda in DEGREES (raw AstDyS units), which is
    // what equinoctial_to_keplerian expects: radians would convert twice.
    loaded.elements = io::AstDysOrbitFitter::equinoctial_to_keplerian(
        orbit.elements(0), orbit.elements(1), orbit.elements(2),
        orbit.elements(3), orbit.elements(4), orbit.elements(5), epoch);
    if (!orbit.covariance.isZero(0.0))
        loaded.covariance_au_day = eq1_cartesian_covariance(orbit);
    if (orbit.has_magnitude)
        loaded.h_and_g = std::make_pair(orbit.h_mag, orbit.g_slope);
    std::cout << "[ioccultcalc] caricato " << path << " (elementi @MJD "
              << orbit.epoch_mjd_tt << " TT"
              << (orbit.has_magnitude ? ", H e G dal record MAG" : "") << ")\n";
    return loaded;
}

std::string OrbitFiles::path_for(const std::string& id) const {
    if (!single_eq1.empty()) return io::expand_home(single_eq1);
    return elements_dir.empty()
               ? std::string()
               : io::expand_home(elements_dir) + "/" + id + ".eq1";
}

std::optional<LoadedOrbit> load_local_orbit(const std::string& id,
                                            const OrbitFiles& files) {
    const std::string path = files.path_for(id);
    const bool has_file = !path.empty() && std::filesystem::exists(path);
    if (!has_file) {
        if (!files.is_eq1_mandatory()) return std::nullopt;
        throw std::runtime_error(
            path.empty() ? "no .eq1 orbit for '" + id +
                               "' (off-line mode: give --eq1 or --elements-dir)"
                         : "orbit file not found: " + path);
    }
    try {
        return load_orbit_eq1(path);
    } catch (const std::exception& e) {
        if (files.is_eq1_mandatory())
            throw std::runtime_error("cannot read orbit file " + path + ": " +
                                     e.what());
        std::cerr << "[ioccultcalc] '" << id << "': errore leggendo " << path
                  << " (" << e.what() << "); fallback a Horizons\n";
        return std::nullopt;
    }
}

std::optional<LoadedOrbit> load_orbit_horizons(const std::string& id,
                                               const time::EpochTDB& epoch,
                                               io::HorizonsClient& horizons) {
    auto elements = horizons.query_elements(id, epoch);
    if (!elements) return std::nullopt;
    LoadedOrbit loaded;
    loaded.elements = *elements;
    return loaded;
}

std::optional<LoadedOrbit> load_orbit(const std::string& id,
                                      const OrbitFiles& files,
                                      const time::EpochTDB& epoch,
                                      io::HorizonsClient& horizons) {
    if (auto local = load_local_orbit(id, files)) return local;
    return load_orbit_horizons(id, epoch, horizons);
}

std::optional<LoadedOrbit> refine_orbit(const LoadedOrbit& orbit,
                                        const std::string& rwo_file,
                                        const AstDynConfig& engine_config) {
    const std::string name = std::filesystem::path(rwo_file).stem().string();
    if (!std::ifstream(rwo_file).good()) {
        std::cout << "[fit] " << name << ": osservazioni assenti (" << rwo_file
                  << "), orbita AstDyS mantenuta\n";
        return std::nullopt;
    }
    try {
        AstDynEngine fitter;
        AstDynConfig config = engine_config;
        config.verbose = false;
        fitter.set_config(config);
        fitter.set_initial_orbit(orbit.elements);
        for (const auto& observation : read_fit_observations(rwo_file))
            fitter.add_observation(observation);
        const auto outcome = fitter.fit_orbit();
        if (!outcome.converged) {
            std::cout << "[fit] " << name << ": NON convergente ("
                      << outcome.exit_reason << "), orbita AstDyS mantenuta\n";
            return std::nullopt;
        }
        // Orbit and covariance stay paired: the fit covariance describes the
        // orbit in use.
        LoadedOrbit refined{outcome.orbit, fit_covariance(outcome),
                            orbit.h_and_g};
        if (!refined.covariance_au_day)
            refined.covariance_au_day = orbit.covariance_au_day;
        report_fit(name, outcome, fit_covariance(outcome).has_value());
        return refined;
    } catch (const std::exception& e) {
        std::cout << "[fit] " << name << ": errore (" << e.what()
                  << "), orbita AstDyS mantenuta\n";
        return std::nullopt;
    }
}

}  // namespace astdyn::pipeline

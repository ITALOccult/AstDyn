#include "astdyn/pipeline/Orbit.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/pipeline/OrbitNongrav.hpp"
#include "astdyn/observations/GaiaSSOReader.hpp"
#include "astdyn/observations/RWOReader.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <array>
#include <filesystem>
#include <tuple>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace astdyn::pipeline {

namespace {

/// The six components of an element vector, in order.
std::array<double, STATE_SIZE> six_values(const Eigen::VectorXd& elements) {
    std::array<double, STATE_SIZE> values{};
    for (int i = 0; i < STATE_SIZE; ++i) values[i] = elements(i);
    return values;
}

}  // namespace

astdyn::Matrix6d eq1_cartesian_jacobian(io::AstDysOrbit orbit) {
    Eigen::Matrix<double, STATE_SIZE, 1> to_si;
    to_si << io::CovarianceIO::kAuKm, 1.0, 1.0, 1.0, 1.0,
        io::CovarianceIO::kDegToRad;
    io::CovarianceIO::to_si(orbit);
    const auto equinoctial = std::apply(
        [](auto... value) {
            return coordinates::EquinoctialElements(
                coordinates::EquinoctialElementValues{value...});
        },
        six_values(orbit.elements));
    // km -> AU and km/s -> AU/day.
    const double per_au = 1.0 / constants::AU;
    const double day_per_au = constants::SECONDS_PER_DAY / constants::AU;
    Eigen::Matrix<double, STATE_SIZE, 1> scale;
    scale << per_au, per_au, per_au, day_per_au, day_per_au, day_per_au;
    return scale.asDiagonal() * equinoctial.jacobian_to_cartesian() *
           to_si.asDiagonal();
}

astdyn::Matrix6d eq1_cartesian_covariance(io::AstDysOrbit orbit) {
    const astdyn::Matrix6d jacobian = eq1_cartesian_jacobian(orbit);
    return jacobian * orbit.covariance * jacobian.transpose();
}

/// The source a published .eq1 names in its first comment (published_eq1:
/// "! <source> orbit, fitted ..."); the default for any other .eq1.
std::string source_named_in(const std::string& path) {
    std::ifstream file(path);
    const std::string marker = "! " + std::string(ITALOCCULT_ORBIT_SOURCE) +
                               " orbit, fitted";
    for (std::string line; std::getline(file, line);)
        if (line.rfind(marker, 0) == 0) return ITALOCCULT_ORBIT_SOURCE;
    return DEFAULT_ORBIT_SOURCE;
}

LoadedOrbit load_orbit_eq1(const std::string& path) {
    const auto orbit = io::CovarianceIO::read_eq1(io::expand_home(path));
    const auto epoch =
        time::to_tdb(time::EpochTT::from_mjd(orbit.epoch_mjd_tt));
    LoadedOrbit loaded;
    loaded.source = source_named_in(io::expand_home(path));
    // read_eq1 gives a in AU and lambda in DEGREES (raw AstDyS units), which is
    // what equinoctial_to_keplerian expects: radians would convert twice.
    loaded.elements = std::apply(
        [&epoch](auto... value) {
            return io::AstDysOrbitFitter::equinoctial_to_keplerian({value...},
                                                                   epoch);
        },
        six_values(orbit.elements));
    if (!orbit.covariance.isZero(0.0))
        loaded.covariance_au_day = eq1_cartesian_covariance(orbit);
    if (orbit.has_magnitude)
        loaded.h_and_g = std::make_pair(orbit.h_mag, orbit.g_slope);
    loaded.nongrav = nongrav_of(orbit);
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

std::optional<LoadedOrbit> refine_orbit(const LoadedOrbit& orbit,
                                        const std::string& rwo_file,
                                        const AstDynConfig& engine_config) {
    auto result = fitted_or_given_orbit(orbit, rwo_file, engine_config);
    if (!result.fit.is_fitted) return std::nullopt;
    return result;
}

std::optional<LoadedOrbit> load_orbit(const std::string& id,
                                      const OrbitFiles& files,
                                      const time::EpochTDB& epoch,
                                      io::HorizonsClient& horizons) {
    if (auto local = load_local_orbit(id, files)) return local;
    return load_orbit_horizons(id, epoch, horizons);
}

}  // namespace astdyn::pipeline

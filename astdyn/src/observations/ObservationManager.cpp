#include "astdyn/observations/ObservationManager.hpp"
#include "astdyn/observations/MPCReader.hpp"
#include "astdyn/observations/RWOReader.hpp"
#include "astdyn/core/Constants.hpp"
#include <algorithm>
#include <fstream>
#include <optional>
#include <sstream>
#include <iostream>

namespace astdyn::observations {

int ObservationManager::load_mpc(const std::string& filename) {
    auto new_obs = MPCReader::readFile(filename);
    for (const auto& obs : new_obs) {
        observations_.push_back(obs);
    }
    return static_cast<int>(new_obs.size());
}

int ObservationManager::load_rwo(const std::string& filename) {
    auto new_obs = RWOReader::readFile(filename);
    for (const auto& obs : new_obs) {
        observations_.push_back(obs);
    }
    return static_cast<int>(new_obs.size());
}

void ObservationManager::add(const OpticalObservation& obs) {
    observations_.push_back(obs);
}

void ObservationManager::sort_by_time() {
    std::sort(observations_.begin(), observations_.end(),
              [](const OpticalObservation& a, const OpticalObservation& b) {
                  return a.time.mjd() < b.time.mjd();
              });
}

namespace {

/// One line "code,ra_bias,dec_bias" (arcsec) of a bias file.
struct BiasLine {
    std::string code;
    double ra_bias_arcsec = 0.0;
    double dec_bias_arcsec = 0.0;
};

std::optional<BiasLine> parse_bias_line(const std::string& line) {
    if (line.empty() || line[0] == '#') return std::nullopt;
    std::stringstream ss(line);
    BiasLine bias;
    if (std::getline(ss, bias.code, ',') && (ss >> bias.ra_bias_arcsec) &&
        ss.ignore() && (ss >> bias.dec_bias_arcsec))
        return bias;
    return std::nullopt;
}

}  // namespace

void ObservationManager::load_biases(const std::string& filename) {
    std::ifstream f(filename);
    if (!f.is_open()) return;

    std::string line;
    while (std::getline(f, line)) {
        const auto bias = parse_bias_line(line);
        if (!bias) continue;
        catalog_biases_[bias->code] = {
            astrometry::Angle::from_arcsec(bias->ra_bias_arcsec),
            astrometry::Angle::from_arcsec(bias->dec_bias_arcsec)};
    }
}

void ObservationManager::apply_biases() {
    for (auto& obs : observations_) {
        auto it = catalog_biases_.find(obs.observatory_code);
        if (it != catalog_biases_.end()) {
            obs.ra = astrometry::RightAscension(obs.ra - it->second.first);
            obs.dec = astrometry::Declination(obs.dec - it->second.second);
        }
    }
}

}  // namespace astdyn::observations

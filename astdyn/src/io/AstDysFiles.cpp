/**
 * @file AstDysFiles.cpp
 * @brief Readers of the observation, element and configuration files of the
 *        AstDyS orbit fitter.
 */

#include "AstDysFiles.hpp"

#include <algorithm>
#include <astdyn/io/AstDysOrbitFitter.hpp>
#include <astdyn/observations/MPCReader.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>

#include "AstDysConstants.hpp"

namespace astdyn::io::astdys {
namespace {

using observations::OpticalObservation;

struct Eq1Records {
    AstDysEquinoctial elements;
    double epoch_mjd = 0.0;
    bool has_elements = false;
    bool has_epoch = false;
};

bool is_recent(const OpticalObservation& observation) {
    const auto [year, month, day, fraction] =
        time::mjd_to_calendar(observation.time.mjd());
    return year >= FIRST_OBSERVATION_YEAR;
}

std::vector<OpticalObservation> read_recent_rwo(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open RWO file: " + filename);
    }
    const auto all = observations::RWOReader::readStream(file);
    std::vector<OpticalObservation> recent;
    std::copy_if(all.begin(), all.end(), std::back_inserter(recent), is_recent);
    return recent;
}

bool is_comment(const std::string& line) {
    return line.empty() || line[0] == '!' || line[0] == '#';
}

void read_record(const std::string& line, Eq1Records& records) {
    std::istringstream fields(line);
    std::string key;
    if (is_comment(line) || !(fields >> key)) return;
    if (key == "EQU") {
        auto& value = records.elements;
        fields >> value.a_au >> value.h >> value.k >> value.p >> value.q >>
            value.lambda_deg;
        records.has_elements = true;
    } else if (key == "MJD") {
        fields >> records.epoch_mjd;
        records.has_epoch = true;
    }
}

EclipticElements read_eq1_elements(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open EQ1 file: " + filename);
    }
    Eq1Records records;
    for (std::string line; std::getline(file, line);) {
        read_record(line, records);
    }
    if (!records.has_elements || !records.has_epoch) {
        throw std::runtime_error("EQ1 file without EQU or MJD record: " +
                                 filename);
    }
    return AstDysOrbitFitter::equinoctial_to_keplerian(
        records.elements, time::EpochTDB::from_mjd(records.epoch_mjd));
}

}  // namespace

std::string format_of(const std::string& filename) {
    const auto found =
        std::find_if(EXTENSION_FORMATS.begin(), EXTENSION_FORMATS.end(),
                     [&](const auto& entry) {
                         return filename.find(entry.first) != std::string::npos;
                     });
    return found == EXTENSION_FORMATS.end() ? "mpc" : found->second;
}

std::string resolved_format(const std::string& filename,
                            const std::string& format) {
    return format == "auto" ? format_of(filename) : format;
}

std::vector<OpticalObservation> read_observations(const std::string& filename,
                                                  const std::string& format) {
    if (format == "rwo") return read_recent_rwo(filename);
    if (format == "mpc") return observations::MPCReader::readFile(filename);
    throw std::runtime_error("Unknown observation format: " + format);
}

EclipticElements read_elements(const std::string& filename,
                               const std::string& format) {
    // .oel files carry the same equinoctial records as .eq1 files.
    if (format == "eq1" || format == "oel") return read_eq1_elements(filename);
    throw std::runtime_error("Unknown elements format: " + format);
}

}  // namespace astdyn::io::astdys

/**
 * @file TessSectorBias.cpp
 * @brief Sector biases of the TESS astrometry, read and removed.
 */
#include "astdyn/observations/TessSectorBias.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "astdyn/core/Constants.hpp"

namespace astdyn::observations {

namespace {

/// Columns of a line: sector, start, end, bias RA, bias Dec.
TessSectorBias sector_from(const std::string& line) {
    std::stringstream fields(line);
    std::string sector;
    TessSectorBias bias;
    char comma = ',';
    std::getline(fields, sector, comma);
    fields >> bias.start_mjd_utc >> comma >> bias.end_mjd_utc >> comma >>
        bias.ra_arcsec >> comma >> bias.dec_arcsec;
    if (!fields) throw std::runtime_error("riga non valida: " + line);
    return bias;
}

void subtract(OpticalObservation& obs, const TessSectorBias& bias) {
    const double dec_rad = obs.dec.to_rad();
    const double ra_rad = obs.ra.to_rad() - bias.ra_arcsec *
                                                constants::ARCSEC_TO_RAD /
                                                std::cos(dec_rad);
    obs.ra = astrometry::RightAscension::from_rad(ra_rad);
    obs.dec = astrometry::Declination::from_rad(
        dec_rad - bias.dec_arcsec * constants::ARCSEC_TO_RAD);
}

}  // namespace

TessSectorBiasTable TessSectorBiasTable::read(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("tabella TESS non leggibile: " + path);
    TessSectorBiasTable table;
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line))
        if (!line.empty()) table.sectors_.push_back(sector_from(line));
    return table;
}

std::optional<TessSectorBias> TessSectorBiasTable::at(double mjd_utc) const {
    for (const auto& sector : sectors_)
        if (mjd_utc >= sector.start_mjd_utc && mjd_utc <= sector.end_mjd_utc)
            return sector;
    return std::nullopt;
}

int TessSectorBiasTable::remove_from(
    std::vector<OpticalObservation>& observations) const {
    int corrected = 0;
    for (auto& obs : observations) {
        if (obs.observatory_code != TESS_STATION_CODE) continue;
        const auto bias = at(obs.time.mjd());
        if (!bias || (bias->ra_arcsec == 0.0 && bias->dec_arcsec == 0.0))
            continue;
        subtract(obs, *bias);
        ++corrected;
    }
    return corrected;
}

}  // namespace astdyn::observations

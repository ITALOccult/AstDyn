/**
 * @file CatalogDebiasing.cpp
 * @brief Reading and use of the JPL catalogue debiasing maps.
 */
#include "astdyn/observations/CatalogDebiasing.hpp"

#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>

#include "CatalogDebiasingConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/HealpixRing.hpp"
#include "astdyn/core/ProcessWide.hpp"

namespace astdyn::observations {

namespace {

using namespace debiasing;

bool starts_with(const std::string& line, const char* tag) {
    return line.rfind(tag, 0) == 0;
}

/// The letters of the line "! a b c ...".
std::string letters_of(const std::string& line) {
    std::string letters;
    for (const char c : line.substr(1))
        if (c != ' ') letters += c;
    return letters;
}

void append_values(const std::string& line, std::vector<float>& values) {
    std::istringstream numbers(line);
    for (float value = 0.0F; numbers >> value;) values.push_back(value);
}

/// Julian years from J2000.0, the epoch of the offsets.
double years_from_j2000(double mjd) {
    return (mjd - constants::MJD2000) / constants::DAYS_PER_YEAR;
}

void move(OpticalObservation& obs, double ra_arcsec, double dec_arcsec) {
    const double dec_rad = obs.dec.to_rad();
    obs.ra = astrometry::RightAscension::from_rad(
        obs.ra.to_rad() - ra_arcsec * constants::ARCSEC_TO_RAD /
                              std::cos(dec_rad));
    obs.dec = astrometry::Declination::from_rad(
        dec_rad - dec_arcsec * constants::ARCSEC_TO_RAD);
}

}  // namespace

JplCatalogDebiasing JplCatalogDebiasing::read(const std::string& path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("tabella di debiasing non leggibile: " + path);
    JplCatalogDebiasing table;
    bool is_letters_next = false;
    for (std::string line; std::getline(in, line);) {
        if (is_letters_next) table.letters_ = letters_of(line);
        is_letters_next = starts_with(line, CATALOGS_TAG);
        if (starts_with(line, NSIDE_TAG))
            table.nside_ =
                std::stoi(line.substr(std::string(NSIDE_TAG).size()));
        if (!line.empty() && line[0] != '!') append_values(line, table.values_);
    }
    table.verify(path);
    return table;
}

void JplCatalogDebiasing::verify(const std::string& path) const {
    const std::size_t expected =
        static_cast<std::size_t>(healpix::pixel_count(nside_)) *
        letters_.size() * VALUES_PER_CATALOG;
    if (nside_ <= 0 || values_.size() != expected)
        throw std::runtime_error("tabella di debiasing non valida: " + path);
}

namespace {

/// The tables already read, by path.
struct ReadTables {
    std::mutex guard;
    std::map<std::string, std::unique_ptr<JplCatalogDebiasing>> by_path;
};

}  // namespace

const JplCatalogDebiasing& JplCatalogDebiasing::cached(
    const std::string& path) {
    auto& tables = core::process_wide<ReadTables>();
    const std::lock_guard<std::mutex> lock(tables.guard);
    auto& table = tables.by_path[path];
    if (!table) table = std::make_unique<JplCatalogDebiasing>(read(path));
    return *table;
}

std::optional<CatalogCorrection> JplCatalogDebiasing::correction(
    char letter, double ra_rad, double dec_rad, double mjd) const {
    const auto column = letters_.find(letter);
    if (letter == ' ' || column == std::string::npos) return std::nullopt;
    const float* v = &values_[(healpix::ring_pixel(nside_, ra_rad, dec_rad) *
                                   letters_.size() +
                               column) *
                              VALUES_PER_CATALOG];
    const double years = years_from_j2000(mjd);
    return CatalogCorrection{
        v[RA_OFFSET] + years * v[RA_DRIFT] / MAS_PER_ARCSEC,
        v[DEC_OFFSET] + years * v[DEC_DRIFT] / MAS_PER_ARCSEC};
}

void restore_catalog_bias(OpticalObservation& obs) {
    move(obs, -obs.catalog_bias_ra_arcsec, -obs.catalog_bias_dec_arcsec);
    obs.catalog_bias_ra_arcsec = obs.catalog_bias_dec_arcsec = 0.0;
}

int JplCatalogDebiasing::debias(
    std::vector<OpticalObservation>& observations) const {
    int debiased = 0;
    for (auto& obs : observations) {
        restore_catalog_bias(obs);
        const auto c = correction(obs.catalog_letter, obs.ra.to_rad(),
                                  obs.dec.to_rad(), obs.time.mjd());
        if (!c) continue;
        move(obs, c->ra_arcsec, c->dec_arcsec);
        obs.catalog_bias_ra_arcsec = c->ra_arcsec;
        obs.catalog_bias_dec_arcsec = c->dec_arcsec;
        ++debiased;
    }
    return debiased;
}

}  // namespace astdyn::observations

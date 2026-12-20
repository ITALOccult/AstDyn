/**
 * @file VeresWeights.cpp
 * @brief The a priori sigmas of Veres et al. (2017).
 */
#include "astdyn/observations/VeresWeights.hpp"
#include "astdyn/observations/Occult4Astrometry.hpp"

#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

#include "VeresWeightsTables.hpp"
#include "astdyn/observations/GaiaSSOConstants.hpp"

namespace astdyn::observations {

namespace {

using namespace veres2017;

char note_of(const OpticalObservation& obs) {
    return obs.note2.empty() ? ' ' : obs.note2[0];
}

bool keeps_own_sigma(const OpticalObservation& obs) {
    return obs.sigma_ra.to_arcsec() >= UNUSABLE_SIGMA_ARCSEC ||
           obs.observatory_code == GAIA_FPR_STATION ||
           obs.observatory_code == OCCULTATION_STATION;
}

bool lists(const char* letters, char letter) {
    return letter != ' ' &&
           std::string(letters).find(letter) != std::string::npos;
}

bool matches(const StationSigma& row, const OpticalObservation& obs,
             double mjd) {
    const bool is_catalog_ok = std::string(row.catalogs).empty() ||
                               lists(row.catalogs, obs.catalog_letter);
    return obs.observatory_code == row.station && is_catalog_ok &&
           mjd >= row.from_mjd && mjd < row.to_mjd;
}

double photographic_sigma_arcsec(double mjd) {
    if (mjd < MJD_1890) return PHOTOGRAPHIC_BEFORE_1890_ARCSEC;
    if (mjd < MJD_1950) return PHOTOGRAPHIC_TO_1950_ARCSEC;
    return PHOTOGRAPHIC_AFTER_1950_ARCSEC;
}

std::optional<double> technique_sigma_arcsec(char note, double mjd) {
    for (const auto& row : TECHNIQUE_SIGMAS)
        if (row.note == note) return row.sigma_arcsec;
    if (std::string(PHOTOGRAPHIC_NOTES).find(note) != std::string::npos)
        return photographic_sigma_arcsec(mjd);
    return std::nullopt;
}

double ccd_sigma_arcsec(const OpticalObservation& obs, double mjd) {
    for (const auto& row : STATION_SIGMAS)
        if (matches(row, obs, mjd)) return row.sigma_arcsec;
    return obs.catalog_letter == ' ' ? CCD_WITHOUT_CATALOG_ARCSEC
                                     : CCD_WITH_CATALOG_ARCSEC;
}

}  // namespace

bool is_veres2017_sigmas_named(const std::string& name) {
    if (name == "astdys") return false;
    if (name == "veres2017") return true;
    throw std::invalid_argument("diffcorr.station_sigmas: '" + name +
                                "' sconosciuta (astdys, veres2017)");
}

double veres2017_sigma_arcsec(const OpticalObservation& obs) {
    const double mjd = obs.time.mjd();
    const auto technique = technique_sigma_arcsec(note_of(obs), mjd);
    return technique ? *technique : ccd_sigma_arcsec(obs, mjd);
}

int apply_veres2017_sigmas(std::vector<OpticalObservation>& observations) {
    int changed = 0;
    for (auto& obs : observations) {
        if (keeps_own_sigma(obs)) continue;
        const auto sigma = astrometry::Angle::from_arcsec(
            veres2017_sigma_arcsec(obs));
        if (sigma.to_arcsec() != obs.sigma_ra.to_arcsec() ||
            sigma.to_arcsec() != obs.sigma_dec.to_arcsec())
            ++changed;
        obs.sigma_ra = obs.sigma_dec = sigma;
        obs.radec_covariance_arcsec2.reset();
    }
    return changed;
}

}  // namespace astdyn::observations

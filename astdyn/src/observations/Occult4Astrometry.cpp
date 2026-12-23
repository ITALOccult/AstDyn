/**
 * @file Occult4Astrometry.cpp
 * @brief Asteroid positions from the occultations recorded by Occult4.
 */
#include "astdyn/observations/Occult4Astrometry.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <sstream>

#include "Occult4AstrometryConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::observations {
namespace {

using namespace occult4;
using Fields = std::vector<std::string>;

/// The pipe-separated values of the first <tag>...</tag> of @p event.
std::optional<Fields> fields_of(const std::string& event,
                                const std::string& tag) {
    const std::string open = "<" + tag + ">";
    const auto start = event.find(open);
    if (start == std::string::npos) return std::nullopt;
    const auto end = event.find("</" + tag + ">", start);
    std::stringstream text(
        event.substr(start + open.size(), end - start - open.size()));
    Fields fields;
    for (std::string field; std::getline(text, field, '|');)
        fields.push_back(field);
    return fields;
}

double number(const Fields& fields, std::size_t index) {
    return index < fields.size() ? std::atof(fields[index].c_str()) : 0.0;
}

double quadrature_mas(double body_arcsec, double star_mas, double floor) {
    const double body_mas = body_arcsec * MAS_PER_ARCSEC;
    return std::max(floor, std::hypot(body_mas, star_mas));
}

bool has_astrometry(const std::string& event, const Fields& body) {
    const auto fit = fields_of(event, "EllipticFit");
    const int quality = fit ? static_cast<int>(number(*fit, FIT_QUALITY)) : 0;
    return number(body, BODY_CHORDS) >= 1.0 &&
           number(body, BODY_UNSEEN_PRIMARY) == 0.0 &&
           quality != QUALITY_SHORT_EVENT &&
           quality != QUALITY_ONE_STAR_OF_DOUBLE;
}

time::EpochUTC reference_time(const Fields& reference) {
    const double day_fraction =
        number(reference, REFERENCE_HOUR) / HOURS_PER_DAY;
    return time::EpochUTC::from_mjd(time::calendar_to_mjd(
        static_cast<int>(number(reference, REFERENCE_YEAR)),
        static_cast<int>(number(reference, REFERENCE_MONTH)),
        static_cast<int>(number(reference, REFERENCE_DAY)), day_fraction));
}

/// Star plus the offsets of the asteroid's centre, and their sigmas.
void place(OpticalObservation& obs, const Fields& star, const Fields& body,
           double floor_mas) {
    const double dec_deg = number(star, STAR_DEC_DEG);
    const double ra_offset_deg = number(body, BODY_DRA_COSDEC_ARCSEC) /
                                 ARCSEC_PER_DEG /
                                 std::cos(dec_deg * constants::DEG_TO_RAD);
    obs.ra = astrometry::RightAscension::from_deg(
        number(star, STAR_RA_HOURS) * DEG_PER_HOUR + ra_offset_deg);
    obs.dec = astrometry::Declination::from_deg(
        dec_deg + number(body, BODY_DDEC_ARCSEC) / ARCSEC_PER_DEG);
    const double ra_mas = quadrature_mas(number(body, BODY_RA_SIGMA_ARCSEC),
                                         number(star, STAR_RA_SIGMA_MAS),
                                         floor_mas);
    const double dec_mas = quadrature_mas(number(body, BODY_DEC_SIGMA_ARCSEC),
                                          number(star, STAR_DEC_SIGMA_MAS),
                                          floor_mas);
    obs.sigma_ra = astrometry::Angle::from_arcsec(ra_mas / MAS_PER_ARCSEC);
    obs.sigma_dec = astrometry::Angle::from_arcsec(dec_mas / MAS_PER_ARCSEC);
    obs.radec_covariance_arcsec2 =
        Eigen::Vector2d(obs.sigma_ra.to_arcsec() * obs.sigma_ra.to_arcsec(),
                        obs.sigma_dec.to_arcsec() * obs.sigma_dec.to_arcsec())
            .asDiagonal();
}

/// The covariance along RA and Dec of the ellipse of @p conjunction and of
/// the star; none without the ellipse.
std::optional<Eigen::Matrix2d> path_covariance_mas2(const Fields& star,
                                                    const Fields& conjunction,
                                                    double floor_mas) {
    const double along_mas = number(conjunction, CONJUNCTION_ALONG_SIGMA_MAS);
    const double across_mas =
        number(conjunction, CONJUNCTION_ACROSS_SIGMA_MAS);
    if (along_mas <= 0.0 || across_mas <= 0.0) return std::nullopt;
    const double angle_rad = number(conjunction, CONJUNCTION_ANGLE_DEG) *
                             constants::DEG_TO_RAD;
    const Eigen::Vector2d across(std::sin(angle_rad), std::cos(angle_rad));
    const Eigen::Vector2d along(across.y(), -across.x());
    const Eigen::Vector2d star_mas(number(star, STAR_RA_SIGMA_MAS),
                                   number(star, STAR_DEC_SIGMA_MAS));
    const double along_floored = std::max(along_mas, floor_mas);
    const double across_floored = std::max(across_mas, floor_mas);
    Eigen::Matrix2d covariance = star_mas.cwiseAbs2().asDiagonal();
    covariance += along_floored * along_floored * along * along.transpose();
    covariance += across_floored * across_floored * across * across.transpose();
    return covariance;
}

void set_covariance(OpticalObservation& obs,
                    const Eigen::Matrix2d& covariance_mas2) {
    const Eigen::Matrix2d covariance_arcsec2 =
        covariance_mas2 / (MAS_PER_ARCSEC * MAS_PER_ARCSEC);
    obs.radec_covariance_arcsec2 = covariance_arcsec2;
    obs.sigma_ra =
        astrometry::Angle::from_arcsec(std::sqrt(covariance_arcsec2(0, 0)));
    obs.sigma_dec =
        astrometry::Angle::from_arcsec(std::sqrt(covariance_arcsec2(1, 1)));
}

/// Replaces the uncorrelated sigmas of place() when the path ones are asked
/// for and the event has them.
void apply_path_sigmas(OpticalObservation& obs, const std::string& event,
                       const Fields& star, const Occult4Selection& selection) {
    if (selection.sigmas != OccultationSigmas::PATH) return;
    const auto conjunction = fields_of(event, "MainAtConjunction");
    if (!conjunction) return;
    const auto covariance_mas2 =
        path_covariance_mas2(star, *conjunction, selection.min_sigma_mas);
    if (covariance_mas2) set_covariance(obs, *covariance_mas2);
}

bool is_of(const std::string& event, const std::string& asteroid) {
    const auto fields = fields_of(event, "Asteroid");
    return fields && !fields->empty() && (*fields)[0] == asteroid;
}

bool is_before(const OpticalObservation& obs, double before_mjd_utc) {
    return before_mjd_utc <= 0.0 || obs.time.mjd() < before_mjd_utc;
}

std::optional<OpticalObservation> observation_of(
    const std::string& event, const Occult4Selection& selection) {
    if (!is_of(event, selection.asteroid)) return std::nullopt;
    const auto star = fields_of(event, "Star");
    const auto body = fields_of(event, "MainBody");
    const auto reference = fields_of(event, "ReferenceTime");
    if (!star || !body || !reference || !has_astrometry(event, *body))
        return std::nullopt;
    OpticalObservation obs;
    obs.time = reference_time(*reference);
    if (!is_before(obs, selection.before_mjd_utc)) return std::nullopt;
    obs.object_designation = selection.asteroid;
    obs.observatory_code = OCCULTATION_STATION;
    obs.catalog_letter = GAIA_DR3_CATALOG;  // no catalogue debiasing
    place(obs, *star, *body, selection.min_sigma_mas);
    apply_path_sigmas(obs, event, *star, selection);
    return obs;
}

bool is_occultation(const OpticalObservation& obs) {
    return obs.observatory_code == OCCULTATION_STATION ||
           obs.observatory_code == TOPOCENTRIC_OCCULTATION_STATION;
}

}  // namespace

OccultationSigmas occultation_sigmas_named(const std::string& name) {
    if (name == "radec") return OccultationSigmas::RADEC;
    if (name == "path") return OccultationSigmas::PATH;
    throw std::invalid_argument("diffcorr.occultations_sigmas: '" + name +
                                "' sconosciuta (radec, path)");
}

std::size_t drop_catalog_occultations(
    const std::vector<OpticalObservation>& occultations,
    std::vector<OpticalObservation>& all) {
    return std::erase_if(all, [&occultations](const auto& obs) {
        return is_occultation(obs) &&
               std::ranges::any_of(occultations, [&obs](const auto& event) {
                   return std::abs(event.time.mjd() - obs.time.mjd()) <
                          SAME_EVENT_DAYS;
               });
    });
}

std::vector<OpticalObservation> read_occult4_astrometry(
    const std::string& path, const Occult4Selection& selection) {
    std::ifstream file(path);
    if (!file)
        throw std::runtime_error("Occult4: cannot open " + path);
    std::stringstream content;
    content << file.rdbuf();
    const std::string text = content.str();
    std::vector<OpticalObservation> observations;
    const std::string separator = "<Event>";
    for (auto start = text.find(separator); start != std::string::npos;) {
        const auto next = text.find(separator, start + separator.size());
        const auto event = text.substr(start, next - start);
        if (auto obs = observation_of(event, selection))
            observations.push_back(*obs);
        start = next;
    }
    return observations;
}

}  // namespace astdyn::observations

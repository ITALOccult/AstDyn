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
#include "Occult4PathSigmas.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::observations {
namespace {

using namespace occult4;
using Fields = std::vector<std::string>;

Fields split_fields(const std::string& content) {
    std::stringstream text(content);
    Fields fields;
    for (std::string field; std::getline(text, field, '|');)
        fields.push_back(field);
    return fields;
}

/// The pipe-separated values of the first <tag>...</tag> of @p event.
std::optional<Fields> fields_of(const std::string& event,
                                const std::string& tag) {
    const std::string open = "<" + tag + ">";
    const auto start = event.find(open);
    if (start == std::string::npos) return std::nullopt;
    const auto end = event.find("</" + tag + ">", start);
    return split_fields(
        event.substr(start + open.size(), end - start - open.size()));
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
    obs.ra = astrometry::RightAscension::from_deg(
        number(star, STAR_RA_HOURS) * DEG_PER_HOUR +
        number(body, BODY_DRA_COSDEC_ARCSEC) / ARCSEC_PER_DEG /
            std::cos(dec_deg * constants::DEG_TO_RAD));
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

/// Replaces the uncorrelated sigmas of place() when the path ones are asked
/// for and the event has them.
void apply_path_sigmas(OpticalObservation& obs, const std::string& event,
                       const Fields& star, const Occult4Selection& selection) {
    if (selection.sigmas != OccultationSigmas::PATH) return;
    const auto conjunction = fields_of(event, "MainAtConjunction");
    if (!conjunction) return;
    const PathEllipse ellipse{
        number(*conjunction, CONJUNCTION_ALONG_SIGMA_MAS),
        number(*conjunction, CONJUNCTION_ACROSS_SIGMA_MAS),
        number(*conjunction, CONJUNCTION_ANGLE_DEG) * constants::DEG_TO_RAD};
    if (!is_measured(ellipse)) return;
    set_covariance(obs, path_covariance_mas2(
                            ellipse,
                            {number(star, STAR_RA_SIGMA_MAS),
                             number(star, STAR_DEC_SIGMA_MAS)},
                            selection.min_sigma_mas));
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

static std::string text_of(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Occult4: cannot open " + path);
    std::stringstream content;
    content << file.rdbuf();
    return content.str();
}

/// The events of @p text, each from its opening tag to the next one.
static std::vector<std::string> events_in(const std::string& text) {
    const std::string separator = "<Event>";
    std::vector<std::string> events;
    for (auto start = text.find(separator); start != std::string::npos;) {
        const auto next = text.find(separator, start + separator.size());
        events.push_back(text.substr(start, next - start));
        start = next;
    }
    return events;
}

}  // namespace

std::vector<OpticalObservation> read_occult4_astrometry(
    const std::string& path, const Occult4Selection& selection) {
    std::vector<OpticalObservation> observations;
    for (const auto& event : events_in(text_of(path)))
        if (auto obs = observation_of(event, selection))
            observations.push_back(*obs);
    return observations;
}

}  // namespace astdyn::observations

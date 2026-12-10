#include "astdyn/pipeline/Search.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>

namespace astdyn::pipeline {

namespace {

constexpr double kMetresPerKm = 1000.0;

bool has_suffix(const std::string& text, const std::string& suffix) {
    return text.size() > suffix.size() &&
           text.compare(text.size() - suffix.size(), suffix.size(), suffix) ==
               0;
}

FallbackCovariance covariance_from_eq1(const std::string& path) {
    const auto raw_orbit = io::CovarianceIO::read_eq1(path);
    auto orbit = raw_orbit;
    io::CovarianceIO::to_si(orbit);  // a -> km, lambda -> rad
    coordinates::EquinoctialElements equinoctial(
        orbit.elements(0), orbit.elements(1), orbit.elements(2),
        orbit.elements(3), orbit.elements(4), orbit.elements(5));
    const auto state_km = equinoctial.to_cartesian();
    const auto epoch =
        time::to_tdb(time::EpochTT::from_mjd(orbit.epoch_mjd_tt));
    const Eigen::Vector3d position_m = state_km.position() * kMetresPerKm;
    const Eigen::Vector3d velocity_m_s = state_km.velocity() * kMetresPerKm;
    return {
        eq1_cartesian_covariance(raw_orbit),
        CartesianState::from_si(epoch, position_m(0), position_m(1),
                                position_m(2), velocity_m_s(0), velocity_m_s(1),
                                velocity_m_s(2), constants::GMS_SI)};
}

double great_circle_deg(double latitude1_deg, double longitude1_deg,
                        double latitude2_deg, double longitude2_deg) {
    constexpr double kRadiansPerDegree = M_PI / 180.0;
    const double half_dlat =
        0.5 * (latitude2_deg - latitude1_deg) * kRadiansPerDegree;
    const double half_dlon =
        0.5 * (longitude2_deg - longitude1_deg) * kRadiansPerDegree;
    const double haversine = std::sin(half_dlat) * std::sin(half_dlat) +
                             std::cos(latitude1_deg * kRadiansPerDegree) *
                                 std::cos(latitude2_deg * kRadiansPerDegree) *
                                 std::sin(half_dlon) * std::sin(half_dlon);
    return 2.0 * std::atan2(std::sqrt(haversine), std::sqrt(1.0 - haversine)) /
           kRadiansPerDegree;
}

}  // namespace

std::vector<Candidate> find_occultations(BodySet& bodies,
                                         const SearchSettings& settings,
                                         AstDynEngine& engine) {
    return astrometry::OccultationLogic::find_multi_asteroid_occultations(
        {bodies.ids(), bodies.ephemerides(), bodies.window().start,
         bodies.window().end, settings},
        engine);
}

std::vector<Candidate> find_spk_system_occultations(
    const std::vector<std::string>& naif_ids, const std::string& kernel_file,
    const TimeWindow& window, const SearchSettings& settings,
    AstDynEngine& engine) {
    std::vector<Candidate> candidates;
    const auto systems = astrometry::OccultationLogic::find_system_occultations(
        {naif_ids, kernel_file, window.start, window.end, settings}, engine);
    for (const auto& system : systems) {
        for (const auto& body : system.bodies)
            candidates.push_back({body.name, system.star, body.params});
    }
    return candidates;
}

FallbackCovariance read_covariance_file(const std::string& path_in) {
    const std::string path = io::expand_home(path_in);
    if (has_suffix(path, ".eq1")) return covariance_from_eq1(path);
    return {io::CovarianceIO::read_file(path), std::nullopt};
}

void apply_uncertainty(std::vector<Candidate>& candidates,
                       const BodySet& bodies,
                       const std::optional<FallbackCovariance>& fallback,
                       AstDynEngine& engine) {
    for (auto& candidate : candidates) {
        const PreparedBody* body = bodies.find(candidate.asteroid_id);
        const bool has_state =
            body != nullptr && body->initial_state.has_value();
        if (has_state && body->covariance_au_day) {
            astrometry::OccultationLogic::apply_uncertainty(
                candidate.params,
                {candidate.star, *body->covariance_au_day,
                 *body->initial_state},
                engine);
        } else if (fallback && fallback->state) {
            astrometry::OccultationLogic::apply_uncertainty(
                candidate.params,
                {candidate.star, fallback->covariance_au_day, *fallback->state},
                engine);
        } else if (fallback && has_state) {
            astrometry::OccultationLogic::apply_uncertainty(
                candidate.params,
                {candidate.star, fallback->covariance_au_day,
                 *body->initial_state},
                engine);
        }
    }
}

std::vector<Candidate> filter_near_observer(
    const std::vector<Candidate>& candidates, double latitude_deg,
    double longitude_deg, double radius_deg) {
    std::vector<Candidate> near;
    for (const auto& candidate : candidates) {
        const double distance_deg = great_circle_deg(
            latitude_deg, longitude_deg, candidate.params.center_lat.to_deg(),
            candidate.params.center_lon.to_deg());
        if (distance_deg < radius_deg) near.push_back(candidate);
    }
    return near;
}

std::vector<Candidate> filter_observable(
    const std::vector<Candidate>& candidates,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris,
    const VisibilityLimits& limits) {
    std::vector<Candidate> observable;
    for (const auto& candidate : candidates) {
        const auto visibility =
            astrometry::OccultationMapper::assess_visibility(
                candidate.params, candidate.star.ra, candidate.star.dec,
                planetary_ephemeris, limits);
        if (visibility.is_observable) observable.push_back(candidate);
    }
    return observable;
}

std::vector<Candidate> keep_star(const std::vector<Candidate>& candidates,
                                 const std::string& source_id) {
    std::vector<Candidate> kept;
    for (const auto& candidate : candidates) {
        if (std::to_string(candidate.star.source_id) == source_id)
            kept.push_back(candidate);
    }
    return kept;
}

ShadowPath compute_shadow_path(
    const Candidate& candidate, double diameter_km,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris) {
    const time::EpochUTC closest_approach_utc =
        time::to_utc(candidate.params.t_ca);
    return astrometry::OccultationMapper::compute_path(
        candidate.params, candidate.star.ra, candidate.star.dec,
        physics::Distance::from_km(diameter_km), closest_approach_utc,
        std::move(planetary_ephemeris));
}

}  // namespace astdyn::pipeline

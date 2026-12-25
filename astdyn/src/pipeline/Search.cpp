#include "astdyn/pipeline/Search.hpp"

#include "astdyn/coordinates/EquinoctialElements.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/io/PathUtils.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>

namespace astdyn::pipeline {

namespace {

bool has_suffix(const std::string& text, const std::string& suffix) {
    return text.size() > suffix.size() &&
           text.compare(text.size() - suffix.size(), suffix.size(), suffix) ==
               0;
}

coordinates::EquinoctialElements equinoctial_of(
    const Eigen::Matrix<double, STATE_SIZE, 1>& elements) {
    return coordinates::EquinoctialElements(
        coordinates::EquinoctialElementValues{
            elements(0), elements(1), elements(2),
            elements(EQUINOCTIAL_P_INDEX), elements(EQUINOCTIAL_Q_INDEX),
            elements(MEAN_LONGITUDE_INDEX)});
}

FallbackCovariance covariance_from_eq1(const std::string& path) {
    const auto raw_orbit = io::CovarianceIO::read_eq1(path);
    auto orbit = raw_orbit;
    io::CovarianceIO::to_si(orbit);  // a -> km, lambda -> rad
    const auto state_km = equinoctial_of(orbit.elements).to_cartesian();
    const auto epoch =
        time::to_tdb(time::EpochTT::from_mjd(orbit.epoch_mjd_tt));
    const Eigen::Vector3d position_m =
        state_km.position() * constants::METERS_PER_KM;
    const Eigen::Vector3d velocity_m_s =
        state_km.velocity() * constants::METERS_PER_KM;
    return {eq1_cartesian_covariance(raw_orbit),
            CartesianState::from_si(
                epoch,
                {position_m(0), position_m(1), position_m(2), velocity_m_s(0),
                 velocity_m_s(1), velocity_m_s(2)},
                physics::GravitationalParameter::sun())};
}

struct GeoPoint {
    double latitude_deg;
    double longitude_deg;
};

double great_circle_deg(GeoPoint from, GeoPoint to) {
    const double half_dlat_rad =
        (to.latitude_deg - from.latitude_deg) * constants::DEG_TO_RAD / 2.0;
    const double half_dlon_rad =
        (to.longitude_deg - from.longitude_deg) * constants::DEG_TO_RAD / 2.0;
    const double haversine =
        std::sin(half_dlat_rad) * std::sin(half_dlat_rad) +
        std::cos(from.latitude_deg * constants::DEG_TO_RAD) *
            std::cos(to.latitude_deg * constants::DEG_TO_RAD) *
            std::sin(half_dlon_rad) * std::sin(half_dlon_rad);
    return 2.0 * std::atan2(std::sqrt(haversine), std::sqrt(1.0 - haversine)) /
           constants::DEG_TO_RAD;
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

std::vector<Candidate> find_spk_system_occultations(const SpkSystemQuery& query,
                                                    AstDynEngine& engine) {
    std::vector<Candidate> candidates;
    const auto systems = astrometry::OccultationLogic::find_system_occultations(
        {query.naif_ids, query.kernel_file, query.window.start,
         query.window.end, query.settings},
        engine);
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

std::vector<Candidate> filter_near_observer(
    const std::vector<Candidate>& candidates, double latitude_deg,
    double longitude_deg, double radius_deg) {
    std::vector<Candidate> near;
    for (const auto& candidate : candidates) {
        const double distance_deg =
            great_circle_deg({latitude_deg, longitude_deg},
                             {candidate.params.center_lat.to_deg(),
                              candidate.params.center_lon.to_deg()});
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
                candidate.params, {candidate.star.ra, candidate.star.dec},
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

// The path needs no ephemeris (v3.1.1 passed it on unused): the parameter
// stays so that the documented pipeline API does not change.
ShadowPath compute_shadow_path(
    const Candidate& candidate, double diameter_km,
    [[maybe_unused]] std::shared_ptr<ephemeris::PlanetaryEphemeris>
        planetary_ephemeris) {
    const time::EpochUTC closest_approach_utc =
        time::to_utc(candidate.params.t_ca);
    return astrometry::OccultationMapper::compute_path(
        candidate.params, {{candidate.star.ra, candidate.star.dec},
                           physics::Distance::from_km(diameter_km),
                           closest_approach_utc});
}

}  // namespace astdyn::pipeline

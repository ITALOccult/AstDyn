#include "OccultationCandidates.hpp"

#include "astdyn/astrometry/ClosestApproachFinder.hpp"
#include "astdyn/astrometry/OccultationFilters.hpp"
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/core/Constants.hpp"

#include "OccultationDebug.hpp"
#include "OccultationRejections.hpp"
#include "OccultationSky.hpp"
#include "OccultationStarPlace.hpp"

#include <algorithm>
#include <iostream>
#include <optional>

namespace astdyn::astrometry::occultation {

namespace {

std::vector<ClosestApproachResult> close_approaches(
    const catalog::ChebyshevSegment& segment, const catalog::Star& star,
    const CandidateSearch& search) {
    const Angle max_separation =
        search_cone(segment, (segment.t_start + segment.t_end) / 2.0,
                    search.config, SEARCH_RADIUS_MARGIN);
    auto approaches = ClosestApproachFinder::find_in_segment(
        segment, star,
        {time::EpochTDB::from_jd(std::max(segment.t_start, search.t_start_jd)),
         time::EpochTDB::from_jd(std::min(segment.t_end, search.t_end_jd)),
         max_separation, CLOSE_APPROACH_SAMPLES});
    if (is_debug_enabled())
        std::cerr << "[DBG]     star " << star.source_id << " G=" << star.g_mag
                  << " -> " << approaches.size() << " CA entro "
                  << max_separation.to_arcsec() << "\"\n";
    return approaches;
}

bool is_beyond_shadow_distance(const ClosestApproachResult& approach,
                               const catalog::ChebyshevSegment& segment,
                               const OccultationConfig& config) {
    const double dist_au =
        std::get<2>(segment.evaluate_all(approach.t_ca.jd()));
    const auto impact =
        physics::Distance::from_m(approach.separation.to_rad() * dist_au *
                                  constants::AU * constants::METERS_PER_KM);
    if (is_debug_enabled())
        std::cerr << "[DBG]       CA jd=" << approach.t_ca.jd()
                  << " sep=" << approach.separation.to_arcsec()
                  << "\" -> impatto=" << impact.to_km()
                  << " km (max=" << config.max_shadow_distance.to_km() << ")\n";
    const bool is_beyond = impact > config.max_shadow_distance;
    if (is_beyond && is_debug_enabled())
        std::cerr << "[DBG]       SCARTATO: impatto oltre "
                     "max_shadow_distance\n";
    return is_beyond;
}

/// Maximum duration: the full shadow width traversed at the shadow speed.
/// Without it max_duration stays at zero, and the duration filter could not
/// tell a short event from an unknown one.
void set_max_duration(OccultationParameters& params, double diameter_km) {
    if (diameter_km > 0.0 && params.shadow_velocity.to_ms() > 0.0) {
        params.max_duration = time::TimeDuration::from_seconds(
            diameter_km * constants::METERS_PER_KM /
            params.shadow_velocity.to_ms());
    }
}

/// The two angles of @p place.
template <typename Frame>
SkyDirection direction_of(const SkyCoord<Frame>& place) {
    return {place.ra(), place.dec()};
}

std::optional<OccultationParameters> evaluate_approach(
    const ClosestApproachResult& approach,
    const catalog::ChebyshevSegment& segment, const catalog::Star& star,
    const CandidateSearch& search) {
    if (is_beyond_shadow_distance(approach, segment, search.config))
        return std::nullopt;
    const auto body = sighting_at(segment, approach.t_ca.jd());
    const SkyDirection star_dir = direction_of(star_at_event(
        star, {approach.t_ca, body.distance, search.config}, search.engine));
    auto params = event_parameters({star_dir, body}, approach.t_ca,
                                   search.engine.getEphemeris().get());
    // The shadow axis is curved: without the higher-order terms the track
    // is ~100 km off two hours from the closest approach.
    set_higher_order_motion(params, segment, star_dir);
    set_max_duration(params, search.diameter_km);
    if (is_rejected(params, star, search.config)) return std::nullopt;
    return params;
}

}  // namespace

Angle search_cone(const catalog::ChebyshevSegment& segment, double jd,
                  const OccultationConfig& config, double margin) {
    const double dist_au = std::get<2>(segment.evaluate_all(jd));
    return Angle::from_rad(
        (config.max_shadow_distance.to_m() * margin) /
        (dist_au * constants::AU * constants::METERS_PER_KM));
}

void append_candidates(std::vector<OccultationCandidate>& results,
                       const catalog::ChebyshevSegment& segment,
                       const catalog::Star& star,
                       const CandidateSearch& search) {
    for (const auto& approach : close_approaches(segment, star, search)) {
        if (auto params = evaluate_approach(approach, segment, star, search))
            results.push_back({"", star, *params});
    }
}

void name_unnamed(std::vector<OccultationCandidate>& candidates,
                  const std::string& asteroid_id) {
    for (auto& candidate : candidates) {
        if (candidate.asteroid_id.empty()) candidate.asteroid_id = asteroid_id;
    }
}

}  // namespace astdyn::astrometry::occultation

/**
 * @file OccultationSystemSearch.cpp
 * @brief Occultation search over the bodies of an SPK kernel, grouped by
 *        occulted star.
 */
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/astrometry/SPKChebyshevEphemeris.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/io/SPKReader.hpp"

#include "OccultationBodySearch.hpp"
#include "OccultationCandidates.hpp"

#include <algorithm>
#include <map>

namespace astdyn::astrometry::occultation {

namespace {

using StarSystems = std::map<unsigned long long, OccultationSystemCandidate>;

/// One body of the kernel with its search settings and the shared result.
struct SystemBodyScan {
    const std::string& id;
    const IChebyshevEphemeris& ephemeris;
    const CandidateSearch& candidates;
    StarSystems& systems;
};

void add_body(StarSystems& systems, const catalog::Star& star,
              const std::string& id, const OccultationParameters& params) {
    if (systems.find(star.source_id) == systems.end())
        systems[star.source_id].star = star;
    BodyOccultation body;
    body.name = id;
    body.params = params;
    body.diameter =
        physics::Distance::from_km(SYSTEM_BODY_PLACEHOLDER_DIAMETER_KM);
    systems[star.source_id].bodies.push_back(body);
}

/// Files under its star every event that @p star gives with the body.
void add_events(const SystemBodyScan& scan,
                const catalog::ChebyshevSegment& segment,
                const catalog::Star& star) {
    std::vector<OccultationCandidate> found;
    append_candidates(found, segment, star, scan.candidates);
    for (const auto& candidate : found)
        add_body(scan.systems, star, scan.id, candidate.params);
}

/// Searches the segment containing `jd`; returns where the next one starts.
double scan_segment(const SystemBodyScan& scan, double jd) {
    const auto& segment =
        scan.ephemeris.get_segment(time::EpochTDB::from_jd(jd));
    const double jd_eval = std::clamp(jd, segment.t_start, segment.t_end);
    const double dist_au = std::get<2>(segment.evaluate_all(jd_eval));
    if (dist_au < MIN_GEOCENTRIC_DISTANCE_AU) return segment.t_end;
    const auto& config = scan.candidates.config;
    for (const auto& star : catalog::find_stars_near_segment(
             catalog::GaiaDR3Catalog::instance(), segment,
             search_cone(segment, jd_eval, config, SYSTEM_SEARCH_RADIUS_MARGIN),
             config.max_mag_star))
        add_events(scan, segment, star);
    return segment.t_end;
}

/// A segment that cannot be read is stepped over by one day.
double scan_segment_or_skip(const SystemBodyScan& scan, double jd) {
    try {
        return scan_segment(scan, jd);
    } catch (...) {
        return jd + 1.0;
    }
}

/// Scans the whole window of @p search, one segment after the other.
void scan_window(const SpkSystemSearch& search, const SystemBodyScan& scan) {
    double jd = search.start.jd();
    while (jd < search.end.jd()) jd = scan_segment_or_skip(scan, jd);
}

void scan_bodies(StarSystems& systems, const SpkSystemSearch& search,
                 const CandidateSearch& candidates, io::SPKReader& kernel) {
    for (const auto& id : search.naif_ids) {
        const SPKChebyshevEphemeris ephemeris(std::stoi(id), kernel,
                                              {search.start, search.end},
                                              candidates.engine.config());
        scan_window(search, {id, ephemeris, candidates, systems});
    }
}

std::vector<OccultationSystemCandidate> scan_kernel(
    const SpkSystemSearch& search, const AstDynEngine& engine) {
    io::SPKReader kernel(search.kernel_path);
    const CandidateSearch candidates{search.config, engine, search.start.jd(),
                                     search.end.jd(), 0.0};
    StarSystems systems;
    scan_bodies(systems, search, candidates, kernel);
    std::vector<OccultationSystemCandidate> results;
    for (auto& entry : systems) results.push_back(entry.second);
    return results;
}

}  // namespace

std::vector<OccultationSystemCandidate> search_system(
    const SpkSystemSearch& search, const AstDynEngine& engine) {
    try {
        return scan_kernel(search, engine);
    } catch (...) {
        // An unreadable kernel or a non-numeric id gives no system.
        return {};
    }
}

}  // namespace astdyn::astrometry::occultation

/**
 * @file OccultationDaySearch.cpp
 * @brief OccultationLogic::find_occultations: one asteroid against the
 *        catalog, one daily Chebyshev segment per OpenMP task.
 */
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include "OccultationCandidates.hpp"
#include "OccultationSearchProgress.hpp"

#include <algorithm>
#include <optional>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace astdyn::astrometry {

namespace {

using occultation::SearchProgress;

/// A daily segment of the body's path and its middle epoch (JD TDB).
struct DaySegment {
    catalog::ChebyshevSegment segment;
    double jd_mid;
};

/// Everything a thread needs to search its share of the days.
struct DaySearch {
    const std::vector<double>& day_starts_jd;
    const OccultationSearchRequest& request;
    const AstDynEngine& engine;
    SearchProgress& progress;
};

std::vector<double> day_starts(const OccultationSearchRequest& request) {
    std::vector<double> starts;
    for (double jd = request.start.jd(); jd < request.end.jd(); jd += 1.0)
        starts.push_back(jd);
    return starts;
}

/// The segment of the day starting at `jd`, or nothing when the body is not
/// a real one at that distance.
std::optional<DaySegment> fit_day(const OccultationSearchRequest& request,
                                  const AstDynEngine& engine, double jd) {
    const double duration = std::min(jd + 1.0, request.end.jd()) - jd;
    const double jd_mid = jd + duration / 2.0;
    auto segment = catalog::fit_chebyshev(request.initial_elements,
                                          time::EpochTDB::from_jd(jd_mid),
                                          duration, engine.config());
    const double dist_au = std::get<2>(segment.evaluate_all(jd_mid));
    if (dist_au < occultation::MIN_GEOCENTRIC_DISTANCE_AU) return std::nullopt;
    return DaySegment{std::move(segment), jd_mid};
}

void name_candidates(std::vector<OccultationCandidate>& found,
                     const std::string& asteroid_id) {
    for (auto& candidate : found) {
        if (candidate.asteroid_id.empty()) candidate.asteroid_id = asteroid_id;
    }
}

void append_day(std::vector<OccultationCandidate>& found, const DaySegment& day,
                const OccultationSearchRequest& request,
                const AstDynEngine& engine) {
    const auto& config = request.config;
    const auto stars = catalog::find_stars_near_segment(
        catalog::GaiaDR3Catalog::instance(), day.segment,
        occultation::search_cone(day.segment, day.jd_mid, config,
                                 occultation::SEARCH_RADIUS_MARGIN),
        config.max_mag_star);
    const occultation::CandidateSearch search{
        config, engine, request.start.jd(), request.end.jd(), 0.0};
    for (const auto& star : stars) {
        occultation::append_candidates(found, day.segment, star, search);
        name_candidates(found, request.asteroid_id);
    }
}

/// Searches one day; false when the day is skipped without counting it as
/// progress (body too close to be real).
bool search_day(std::vector<OccultationCandidate>& found,
                const OccultationSearchRequest& request,
                const AstDynEngine& engine, double jd) {
    try {
        const auto day = fit_day(request, engine, jd);
        if (!day) return false;
        append_day(found, *day, request, engine);
    } catch (...) {
        // A day whose segment or stars cannot be obtained is left out so
        // that the other days are still searched; it counts as done.
        return true;
    }
    return true;
}

/// Runs inside the parallel region: the days are shared among the threads.
void search_shared_days(const DaySearch& search,
                        std::vector<OccultationCandidate>& results) {
    std::vector<OccultationCandidate> found;
    const auto& days = search.day_starts_jd;
#pragma omp for schedule(dynamic)
    for (std::size_t i = 0; i < days.size(); ++i) {
        if (search.progress.is_cancelled()) continue;
        if (search_day(found, search.request, search.engine, days[i]))
            search.progress.count_segment();
    }
#pragma omp critical
    results.insert(results.end(), found.begin(), found.end());
}

}  // namespace

std::vector<OccultationCandidate> OccultationLogic::find_occultations(
    const OccultationSearchRequest& request, AstDynEngine& engine) {
    const auto days = day_starts(request);
    SearchProgress progress(request.progress, days.size());
    std::vector<OccultationCandidate> results;
    const DaySearch search{days, request, engine, progress};
#pragma omp parallel
    search_shared_days(search, results);
    std::sort(results.begin(), results.end(),
              [](const OccultationCandidate& a, const OccultationCandidate& b) {
                  return a.params.t_ca.mjd() < b.params.t_ca.mjd();
              });
    return results;
}

}  // namespace astdyn::astrometry

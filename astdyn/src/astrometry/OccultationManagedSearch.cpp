/**
 * @file OccultationManagedSearch.cpp
 * @brief Occultation search over the asteroids of a
 *        ChebyshevEphemerisManager.
 */
#include "astdyn/astrometry/OccultationLogicConstants.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"

#include "OccultationBodySearch.hpp"
#include "OccultationCandidates.hpp"
#include "OccultationDebug.hpp"

#include <algorithm>
#include <exception>
#include <iostream>

namespace astdyn::astrometry::occultation {

namespace {

/// One managed body with its search settings.
struct BodyScan {
    const std::string& id;
    const IChebyshevEphemeris& ephemeris;
    const CandidateSearch& candidates;
};

bool is_known(const ManagedBodiesSearch& search, const std::string& id) {
    if (search.manager.has_body(id)) return true;
    if (is_debug_enabled())
        std::cerr << "[DBG] '" << id
                  << "' NON e' nel manager -> Horizons non ha "
                     "restituito elementi\n";
    return false;
}

void print_diameter(const std::string& id, double diameter_km,
                    const OccultationConfig& config) {
    if (!is_debug_enabled()) return;
    std::cerr << "[DBG] '" << id << "' diametro=" << diameter_km
              << " km (filtro min=" << config.min_asteroid_diameter_km
              << " max=" << config.max_asteroid_diameter_km << ")\n";
}

bool is_below_minimum(double diameter_km, const OccultationConfig& config) {
    const double min_km = config.min_asteroid_diameter_km;
    const bool is_below =
        min_km > MIN_DIAMETER_FILTER_KM && diameter_km < min_km;
    if (is_below && is_debug_enabled())
        std::cerr << "[DBG]   SCARTATO: diametro sotto soglia min\n";
    return is_below;
}

bool is_above_maximum(double diameter_km, const OccultationConfig& config) {
    const double max_km = config.max_asteroid_diameter_km;
    const bool is_above =
        max_km > MIN_DIAMETER_FILTER_KM && diameter_km > max_km;
    if (is_above && is_debug_enabled())
        std::cerr << "[DBG]   SCARTATO: diametro sopra soglia max\n";
    return is_above;
}

/// Applied BEFORE the path is searched: a body outside the limits costs
/// nothing (large bodies make long paths and hundreds of cone queries).
bool is_diameter_rejected(double diameter_km, const OccultationConfig& config) {
    return is_below_minimum(diameter_km, config) ||
           is_above_maximum(diameter_km, config);
}

void print_segment(const catalog::ChebyshevSegment& segment, double dist_au,
                   Angle radius, double max_mag) {
    if (!is_debug_enabled()) return;
    std::cerr << "[DBG]   segmento [" << segment.t_start << ", "
              << segment.t_end << "] dist=" << dist_au
              << " AU  raggio_cono=" << radius.to_arcsec()
              << "\"  mag_max=" << max_mag << "\n";
}

/// Catalogue stars around the track of @p segment at @p jd_eval.
std::vector<catalog::Star> stars_near_track(
    const catalog::ChebyshevSegment& segment, double jd_eval, double dist_au,
    const OccultationConfig& config) {
    const Angle radius =
        search_cone(segment, jd_eval, config, SEARCH_RADIUS_MARGIN);
    print_segment(segment, dist_au, radius, config.max_mag_star);
    auto stars =
        catalog::find_stars_near_segment(catalog::GaiaDR3Catalog::instance(),
                                         segment, radius, config.max_mag_star);
    if (is_debug_enabled())
        std::cerr << "[DBG]   stelle restituite dal catalogo: " << stars.size()
                  << "\n";
    return stars;
}

/// Searches the segment containing `jd`; returns where the next one starts.
/// Names every new candidate: a star can be approached twice per segment.
double scan_segment(std::vector<OccultationCandidate>& results,
                    const BodyScan& scan, double jd) {
    const auto& segment =
        scan.ephemeris.get_segment(time::EpochTDB::from_jd(jd));
    const double jd_eval = std::clamp(jd, segment.t_start, segment.t_end);
    const double dist_au = std::get<2>(segment.evaluate_all(jd_eval));
    if (dist_au < MIN_GEOCENTRIC_DISTANCE_AU) return segment.t_end;
    for (const auto& star :
         stars_near_track(segment, jd_eval, dist_au, scan.candidates.config)) {
        append_candidates(results, segment, star, scan.candidates);
        name_unnamed(results, scan.id);
    }
    return segment.t_end;
}

/// A segment that fails is reported and stepped over by one day.
double scan_segment_reporting(std::vector<OccultationCandidate>& results,
                              const BodyScan& scan, double jd) {
    try {
        return scan_segment(results, scan, jd);
    } catch (const std::exception& e) {
        std::cerr << "[DBG] ECCEZIONE @ jd=" << jd << " : " << e.what() << "\n";
        return jd + 1.0;
    } catch (...) {
        std::cerr << "[DBG] ECCEZIONE SCONOSCIUTA @ jd=" << jd << "\n";
        return jd + 1.0;
    }
}

/// Scans the whole window of @p search, one segment after the other.
void scan_window(std::vector<OccultationCandidate>& results,
                 const ManagedBodiesSearch& search, const BodyScan& scan) {
    double jd = search.start.jd();
    while (jd < search.end.jd() - WINDOW_END_TOLERANCE_DAYS)
        jd = scan_segment_reporting(results, scan, jd);
}

void scan_body(std::vector<OccultationCandidate>& results,
               const ManagedBodiesSearch& search, const AstDynEngine& engine,
               const std::string& id) {
    const double diameter_km = search.manager.get_diameter(id);
    print_diameter(id, diameter_km, search.config);
    if (is_diameter_rejected(diameter_km, search.config)) return;
    const CandidateSearch candidates{search.config, engine, search.start.jd(),
                                     search.end.jd(), diameter_km};
    const BodyScan scan{id, search.manager.get_ephemeris(id), candidates};
    scan_window(results, search, scan);
}

}  // namespace

std::vector<OccultationCandidate> search_managed_bodies(
    const ManagedBodiesSearch& search, const AstDynEngine& engine) {
    std::vector<OccultationCandidate> results;
    for (const auto& id : search.ids) {
        if (is_known(search, id)) scan_body(results, search, engine, id);
    }
    return results;
}

}  // namespace astdyn::astrometry::occultation

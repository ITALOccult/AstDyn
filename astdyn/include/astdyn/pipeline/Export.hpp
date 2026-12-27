#pragma once
/**
 * @file Export.hpp
 * @brief Phase 10 of the occultation pipeline: export of the predictions.
 *
 * to_occult_event() turns a Candidate into the record of the Occult4
 * occelmnt format (the one OccultWatcher reads); the writers save a list of
 * them as occelmnt XML or as the native JSON, and the shadow paths as SVG maps.
 *
 * @code
 * using namespace astdyn::pipeline;
 * std::vector<OccultationEvent> records;
 * for (const auto& event : events) {
 *     const PreparedBody* body = bodies.find(event.asteroid_id);
 *     records.push_back(to_occult_event(event, *body->elements,
 * body->physics));
 * }
 * write_occelmnt_xml(records, "out/events.xml");
 * @endcode
 */

#include "astdyn/astrometry/OccultationEvent.hpp"
#include "astdyn/pipeline/Search.hpp"

#include <string>
#include <vector>

namespace astdyn::pipeline {

using astrometry::OccultationEvent;

/// OccultationEvent::warnings of an event whose star lacks some data, from
/// the Gaia archive not answering or having none: the error of the path is
/// the orbit's alone; V is G, and the magnitude drop approximate.
inline constexpr const char* STAR_ERRORS_MISSING_WARNING =
    "star_errors_missing";
inline constexpr const char* STAR_COLOURS_MISSING_WARNING =
    "star_colours_missing";

/**
 * @brief occelmnt record of one event.
 *
 * @param elements  orbit of the occulting body, written as the low-precision
 *                  <Orbit> record (plotting only).
 * @param physics   name, diameter, H and G; an empty name is looked up in
 *                  the local catalogue, then the number is used.
 *
 * The star gets its positional designation (Jhhmmss.ss+ddmmss.s), since
 * Occult4 does not know Gaia source_ids; the source_id stays in the JSON.
 * Star V and R come from Gaia G, BP, RP (BP and RP from the Gaia archive when
 * the local catalogue lacks them and the session is on line).
 */
[[nodiscard]] OccultationEvent to_occult_event(
    const Candidate& candidate, const KeplerianElements& elements,
    const AsteroidPhysics& physics);

/// Positional star designation as Occult4 writes it: RA rounded, Dec truncated.
[[nodiscard]] std::string positional_star_designation(double ra_hours,
                                                      double dec_deg);

/// Writes @p events as occelmnt XML, creating the directory; false on failure.
bool write_occelmnt_xml(const std::vector<OccultationEvent>& events,
                        const std::string& path);

/**
 * @brief Asks the Gaia archive, in one query, for the colours (BP, RP) of the
 *        stars of @p candidates that the local cache lacks.
 *
 * Optional: to_occult_event() asks star by star otherwise, which is the slow
 * part of a search with many events. When the archive does not answer, one
 * more try is made; then the stars are not asked one by one, and the events
 * carry STAR_COLOURS_MISSING_WARNING. Does nothing with a local star list
 * (use_star_list()) or off line: the archive is never asked then.
 * @return the number of stars newly cached.
 */
std::size_t prefetch_star_photometry(const std::vector<Candidate>& candidates);

/// As prefetch_star_photometry(), for the astrometric errors that
/// OccultationLogic::apply_uncertainty() needs; call it before.
std::size_t prefetch_star_errors(const std::vector<Candidate>& candidates);

/// Writes @p events as the native JSON (with the SCOPE fields), creating the
/// directory; false on failure.
bool write_events_json(const std::vector<OccultationEvent>& events,
                       const std::string& path);

/// One map line: the path and its legend.
struct MapEntry {
    ShadowPath path;
    std::string label;
    std::string color = "#ef4444";
};

/// Map view: centre and zoom (1 = whole Earth).
struct MapView {
    double center_latitude_deg = 0.0;
    double center_longitude_deg = 0.0;
    double zoom = 1.0;
};

/// Writes an SVG world map with every entry, creating the directory; false on
/// failure.
bool write_map_svg(
    const std::vector<MapEntry>& entries, const std::string& path,
    const MapView& view,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris);

/// Writes the shadow paths of @p entries as KML (Google Earth), one placemark
/// per entry named by its label, creating the directory. Colours are not used.
/// @return false when the file could not be written.
bool write_paths_kml(const std::vector<MapEntry>& entries,
                     const std::string& path);

}  // namespace astdyn::pipeline

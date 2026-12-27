#include "astdyn/pipeline/Export.hpp"

#include "ExportSections.hpp"

#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/catalog/GaiaToJohnson.hpp"
#include "astdyn/coordinates/CelestialToTerrestrial.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/io/OccultationJSONIO.hpp"
#include "astdyn/io/OccultationXMLIO.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>

namespace astdyn::pipeline {

using namespace astdyn::astrometry;

namespace {

/// A directory that cannot be created is not an exception here: the writer that
/// follows fails to open the file and returns false, the outcome callers check.
void create_parent_directory(const std::string& path) {
    const auto parent = std::filesystem::path(path).parent_path();
    std::error_code ignored;
    if (!parent.empty()) std::filesystem::create_directories(parent, ignored);
}

std::vector<int64_t> source_ids_of(const std::vector<Candidate>& candidates) {
    std::vector<int64_t> source_ids;
    for (const auto& candidate : candidates)
        source_ids.push_back(candidate.star.source_id);
    return source_ids;
}

/// The physics with the catalogue name of @p asteroid_id when it has none.
AsteroidPhysics named_physics(AsteroidPhysics physics,
                              const std::string& asteroid_id) {
    if (physics.name.empty()) physics.name = catalog_asteroid_name(asteroid_id);
    return physics;
}

export_sections::EventContext event_context(const Candidate& cand) {
    const time::EpochUTC t_utc = time::to_utc(cand.params.t_ca);
    const auto [year, month, day, fraction] =
        time::mjd_to_calendar(t_utc.mjd());
    return {cand, time::to_tt(t_utc), year, month, day, fraction};
}

/// What the Gaia archive did not give about the star.
std::vector<std::string> star_warnings(const OccultationEvent& ev,
                                       const OccultationParameters& params) {
    std::vector<std::string> warnings;
    if (params.is_star_error_missing)
        warnings.push_back(STAR_ERRORS_MISSING_WARNING);
    if (ev.is_mag_v_from_g)
        warnings.push_back(STAR_COLOURS_MISSING_WARNING);
    return warnings;
}

}  // namespace

OccultationEvent to_occult_event(const Candidate& cand,
                                 const KeplerianElements& el,
                                 const AsteroidPhysics& physics) {
    const AsteroidPhysics body = named_physics(physics, cand.asteroid_id);
    const export_sections::EventContext context = event_context(cand);
    OccultationEvent ev;
    export_sections::fill_elements(ev, context);
    export_sections::fill_earth_and_star(ev, context);
    export_sections::fill_object(ev, context, el, body);
    export_sections::fill_errors(ev, context, ev.diameter_km);
    export_sections::fill_identity(ev, context);
    ev.warnings = star_warnings(ev, cand.params);
    return ev;
}

bool write_occelmnt_xml(const std::vector<OccultationEvent>& events,
                        const std::string& path) {
    create_parent_directory(path);
    return io::OccultationXMLIO::write_file(events, path);
}

std::size_t prefetch_star_photometry(const std::vector<Candidate>& candidates) {
    return catalog::GaiaDR3Catalog::instance().prefetch_photometry(
        source_ids_of(candidates));
}

std::size_t prefetch_star_errors(const std::vector<Candidate>& candidates) {
    std::vector<int64_t> source_ids;
    for (const auto& [asteroid_id, star, params] : candidates) {
        if (star.ra_error_mas == 0.0 && star.pmra_error_mas_yr == 0.0)
            source_ids.push_back(star.source_id);
    }
    if (source_ids.empty()) return 0;
    return catalog::GaiaDR3Catalog::instance().prefetch_astrometric_errors(
        source_ids);
}

bool write_events_json(const std::vector<OccultationEvent>& events,
                       const std::string& path) {
    create_parent_directory(path);
    return io::OccultationJSONIO::write_file(events, path);
}

bool write_map_svg(
    const std::vector<MapEntry>& entries, const std::string& path,
    const MapView& view,
    std::shared_ptr<ephemeris::PlanetaryEphemeris> planetary_ephemeris) {
    astrometry::MapLayers layers;
    for (const auto& entry : entries) {
        layers.paths.push_back(entry.path);
        layers.labels.push_back(entry.label);
        layers.colors.push_back(entry.color);
    }
    create_parent_directory(path);
    return OccultationMapper::export_global_svg(
        layers, path, std::move(planetary_ephemeris),
        {Angle::from_deg(view.center_latitude_deg),
         Angle::from_deg(view.center_longitude_deg), view.zoom});
}

bool write_paths_kml(const std::vector<MapEntry>& entries,
                     const std::string& path) {
    std::vector<ShadowPath> paths;
    std::vector<std::string> labels;
    for (const auto& entry : entries) {
        paths.push_back(entry.path);
        labels.push_back(entry.label);
    }
    create_parent_directory(path);
    return OccultationMapper::export_kml(paths, labels, path);
}

}  // namespace astdyn::pipeline

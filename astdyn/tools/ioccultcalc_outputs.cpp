#include <algorithm>
#include <iostream>
#include <sstream>

#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// Star, body and orbit of an event.
struct PredictedCandidate {
    Candidate candidate;
    AsteroidPhysics physics;
    KeplerianElements elements;
    ShadowPath path;
};

/// One predicted event ready for export: the candidate, its body and path.
struct PredictedEvent : PredictedCandidate {
    std::string orbit_source = DEFAULT_ORBIT_SOURCE;
    bool is_gaia_fpr_missing = false;
    astrometry::OrbitUsed orbit_used;
    std::optional<ShapeBands> shape_bands;
};

PredictedEvent predicted_event(const Candidate& candidate,
                               const BodySet& bodies, Session& session) {
    PredictedEvent event{
        {candidate, AsteroidPhysics{}, KeplerianElements{}, ShadowPath{}}};
    event.physics.diameter_km = kDefaultAsteroidDiameterKm;
    if (const PreparedBody* body = bodies.find(candidate.asteroid_id)) {
        event.physics = body->physics;
        event.orbit_source = body->orbit_source;
        event.is_gaia_fpr_missing = body->is_gaia_fpr_missing;
        event.orbit_used = body->fit;
        if (body->elements) event.elements = *body->elements;
    } else if (session.engine().has_orbit()) {
        event.elements = session.engine().orbit();
    }
    event.path = compute_shadow_path(candidate, event.physics.diameter_km,
                                     session.planetary_ephemeris());
    return event;
}

std::vector<OccultationEvent> occult_records(
    const std::vector<PredictedEvent>& events) {
    std::vector<Candidate> candidates;
    for (const auto& event : events) candidates.push_back(event.candidate);
    prefetch_star_photometry(candidates);
    std::vector<OccultationEvent> records;
    for (const auto& event : events) {
        records.push_back(
            to_occult_event(event.candidate, event.elements, event.physics));
        records.back().elements_source = event.orbit_source;
        if (event.is_gaia_fpr_missing)
            records.back().warnings.push_back(GAIA_FPR_MISSING_WARNING);
        records.back().orbit_used = event.orbit_used;
        records.back().orbit_used->source = event.orbit_source;
        if (event.shape_bands)
            records.back().shape_report = event.shape_bands->report;
    }
    return records;
}

/// Says on the standard error which events lack data of their star.
void report_missing_star_data(const std::vector<OccultationEvent>& records) {
    for (const auto& record : records) {
        for (const auto& [warning, consequence] : STAR_WARNING_TEXTS) {
            if (std::ranges::count(record.warnings, warning) == 0) continue;
            std::cerr << "[stelle] ATTENZIONE: (" << record.object_number
                      << ") Gaia DR3 " << record.gaia_source_id << ": "
                      << consequence << "\n";
        }
    }
}

/// What a writer did, and how to name it in the report.
struct WrittenFile {
    bool is_written;
    std::size_t event_count;
    std::string format;
    std::string path;
};

/// A caller such as OccultWatcher reads the file after a zero exit code:
/// a file that could not be written is an error (exit 1), not a warning.
void report_written(const WrittenFile& file) {
    if (!file.is_written) throw std::runtime_error("cannot write " + file.path);
    std::cout << "[ioccultcalc] Saved " << file.event_count << " events"
              << file.format << " to " << file.path << "\n";
}

/// XML and JSON are independent: either one alone is written.
void write_event_files(const std::vector<OccultationEvent>& records,
                       const OutputFiles& files, const std::string& note) {
    if (!files.xml.empty()) {
        const std::string xml_path = files.in_directory(files.xml);
        report_written({write_occelmnt_xml(records, xml_path), records.size(),
                        note.empty() ? "" : " (" + note + ")", xml_path});
    }
    if (!files.json.empty()) {
        const std::string json_path = files.in_directory(files.json);
        report_written({write_events_json(records, json_path), records.size(),
                        " (" + (note.empty() ? "" : note + ", ") + "JSON)",
                        json_path});
    }
}

MapEntry map_entry(const PredictedEvent& event, std::size_t index) {
    static const std::vector<std::string> kMapColors = {
        "#ef4444", "#3b82f6", "#22c55e", "#eab308", "#8b5cf6"};
    return {event.path,
            event.candidate.asteroid_id + " - " +
                std::to_string(event.candidate.star.source_id),
            kMapColors[index % kMapColors.size()]};
}

/// The lines of each event: one, or more with shape models.
using EventEntries = std::vector<std::vector<MapEntry>>;

std::vector<MapEntry> flattened(const EventEntries& events) {
    std::vector<MapEntry> entries;
    for (const auto& event : events)
        entries.insert(entries.end(), event.begin(), event.end());
    return entries;
}

/// Every path in one KML (--kml) and one map with every event
/// (--svg-output).
void write_overview_maps(const EventEntries& events, const OutputFiles& files,
                         const MapView& overview, Session& session) {
    const std::vector<MapEntry> entries = flattened(events);
    if (!files.kml.empty()) {
        const std::string kml_path = files.in_directory(files.kml);
        report_written({write_paths_kml(entries, kml_path), events.size(),
                        " (KML)", kml_path});
    }
    if (!files.svg.empty()) {
        const std::string svg_path = files.in_directory(files.svg);
        report_written({write_map_svg(entries, svg_path, overview,
                                      session.planetary_ephemeris()),
                        events.size(), " (SVG)", svg_path});
    }
}

/// One map per event in the output directory.
void write_event_map(const std::vector<MapEntry>& entries,
                     const Candidate& candidate, const OutputFiles& files,
                     Session& session) {
    std::stringstream name;
    name << files.prefix << "_" << candidate.asteroid_id << "_"
         << candidate.star.source_id << "_"
         << static_cast<int>(candidate.params.t_ca.mjd()) << ".svg";
    const MapView view{candidate.params.center_lat.to_deg(),
                       candidate.params.center_lon.to_deg(), SINGLE_EVENT_ZOOM};
    const std::string svg_path = files.in_directory(name.str());
    report_written(
        {write_map_svg(entries, svg_path, view, session.planetary_ephemeris()),
         1, " (SVG)", svg_path});
}

/// The overview map: centred on --map-lat/--map-lon, else on the site.
MapView overview_view(const po::variables_map& vm) {
    const bool has_site = vm.count("lat") && vm.count("lon");
    const double site_latitude_deg = has_site ? vm["lat"].as<double>() : 0.0;
    const double site_longitude_deg = has_site ? vm["lon"].as<double>() : 0.0;
    return {
        vm.count("map-lat") ? vm["map-lat"].as<double>() : site_latitude_deg,
        vm.count("map-lon") ? vm["map-lon"].as<double>() : site_longitude_deg,
        vm["zoom"].as<double>()};
}

void write_maps(const std::vector<PredictedEvent>& events,
                const OutputFiles& files, const MapView& overview,
                Session& session) {
    EventEntries entries;
    for (std::size_t index = 0; index < events.size(); ++index)
        entries.push_back(entries_with_shapes(map_entry(events[index], index),
                                              events[index].shape_bands));
    write_overview_maps(entries, files, overview, session);
    if (files.directory.empty()) return;
    for (std::size_t index = 0; index < events.size(); ++index)
        write_event_map(entries[index], events[index].candidate, files,
                        session);
}

}  // namespace

void export_events(const Prediction& prediction,
                   const std::vector<Candidate>& candidates,
                   const OutputFiles& outputs) {
    if (candidates.empty()) {
        if (outputs.should_write_empty)
            write_event_files({}, outputs, "write_empty");
        return;
    }
    RequestedShapes shapes(prediction.cli);
    std::vector<PredictedEvent> events;
    for (const auto& candidate : candidates) {
        events.push_back(
            predicted_event(candidate, prediction.bodies, prediction.session));
        events.back().shape_bands =
            shapes.bands_of(candidate, events.back().physics.diameter_km);
    }
    if (!outputs.xml.empty() || !outputs.json.empty()) {
        const auto records = occult_records(events);
        report_missing_star_data(records);
        write_event_files(records, outputs, "");
    }
    write_maps(events, outputs, overview_view(prediction.cli.vm),
               prediction.session);
}

}  // namespace ioccultcalc

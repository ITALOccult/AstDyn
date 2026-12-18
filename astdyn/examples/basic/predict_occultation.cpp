// predict_occultation: a complete off-line prediction with the astdyn::pipeline
// API, one call per phase. It is what `ioccultcalc --off-line-mode` does for
// one asteroid.
//
//   predict_occultation <orbit.eq1> <stars.csv> <asteroid-info.csv> <start
//   date> <days> <out.xml>
//
// The planetary ephemeris comes from ASTDYN_EPHEMERIS_PATH, the Earth
// orientation (IERS finals2000A.all) from ASTDYN_EOP_FILE. Formats:
// docs/FORMATS.md.

#include <astdyn/pipeline/Pipeline.hpp>

#include <cstdlib>
#include <filesystem>
#include <iostream>

using namespace astdyn::pipeline;

namespace {

struct Arguments {
    std::string orbit_file, star_file, info_file, start, days, output_file;
};

std::vector<OccultationEvent> predict(const Arguments& arguments,
                                      const std::string& asteroid_id) {
    SessionOptions options;
    options.planetary_ephemeris_file = std::getenv("ASTDYN_EPHEMERIS_PATH");
    options.is_offline = true;
    Session session(options);  // phase 1

    use_star_list(load_star_csv(arguments.star_file));  // phase 2
    const TimeWindow window = TimeWindow::from_jd(
        parse_epoch_to_jd(arguments.start), std::stod(arguments.days));

    const LoadedOrbit orbit = load_orbit_eq1(arguments.orbit_file);  // phase 3
    const auto info = read_asteroid_info(arguments.info_file);       // phase 4
    const auto row = info.find(asteroid_id);
    astdyn::io::HorizonsClient horizons;  // never called off line
    const PhysicsSources sources{row == info.end() ? nullptr : &row->second,
                                 orbit.h_and_g, true};
    const AsteroidPhysics physics =
        resolve_asteroid_physics(asteroid_id, sources, horizons);

    BodySet bodies(session.config(), window);  // phase 5
    bodies.add_asteroid(asteroid_id, orbit, physics);

    SearchSettings settings = session.config().occultation_settings;  // phase 6
    settings.max_mag_star =
        99.0;  // the stars of the file were chosen by the caller
    std::vector<Candidate> candidates =
        find_occultations(bodies, settings, session.engine());
    apply_uncertainty(candidates, bodies, std::nullopt,
                      session.engine());  // phase 7

    std::vector<OccultationEvent> events;  // phases 9-10
    for (const auto& candidate : candidates) {
        const ShadowPath path = compute_shadow_path(
            candidate, physics.diameter_km, session.planetary_ephemeris());
        std::cout << candidate.asteroid_id << " occults Gaia DR3 "
                  << candidate.star.source_id << ": " << path.center_line.size()
                  << " points on the centre line, cross-track 1-sigma "
                  << candidate.params.cross_track_uncertainty.to_km()
                  << " km\n";
        events.push_back(to_occult_event(candidate, orbit.elements, physics));
    }
    shutdown_stars();
    return events;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 7 || std::getenv("ASTDYN_EPHEMERIS_PATH") == nullptr) {
        std::cerr << "usage: ASTDYN_EPHEMERIS_PATH=de440s.bsp " << argv[0]
                  << " <orbit.eq1> <stars.csv> <asteroid-info.csv> <start "
                     "date> <days> <out.xml>\n";
        return 1;
    }
    try {
        const Arguments arguments{argv[1], argv[2], argv[3],
                                  argv[4], argv[5], argv[6]};
        const std::string asteroid_id =
            std::filesystem::path(arguments.orbit_file).stem().string();
        const auto events = predict(arguments, asteroid_id);
        write_occelmnt_xml(events, arguments.output_file);
        std::cout << events.size() << " events written to "
                  << arguments.output_file << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}

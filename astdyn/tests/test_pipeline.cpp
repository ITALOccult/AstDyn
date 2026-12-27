/**
 * @file test_pipeline.cpp
 * @brief The phases of astdyn::pipeline that need no planetary ephemeris:
 *        inputs, orbit loading, physical data, covariance, filters, export
 *        helpers. The full chain is checked end to end by running ioccultcalc.
 */

#include <gtest/gtest.h>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/pipeline/Pipeline.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>

using namespace astdyn;
using namespace astdyn::pipeline;

namespace {

const std::string kEq1WithCovariance = std::string(ASTDYN_TEST_DATA_DIR) + "/../../data/17030.eq1";

struct OfflineGuard {
    OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::On); }
    ~OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::Off); }
};

Candidate candidate_centred_at(double latitude_deg, double longitude_deg, int64_t source_id) {
    Candidate candidate;
    candidate.asteroid_id = "17030";
    candidate.star.source_id = source_id;
    candidate.params.center_lat = astrometry::Angle::from_deg(latitude_deg);
    candidate.params.center_lon = astrometry::Angle::from_deg(longitude_deg);
    return candidate;
}

} // namespace

TEST(PipelineInputs, AsteroidListTakesNumbersRangesAndNames) {
    EXPECT_EQ(parse_asteroid_list("9091,420248"), (std::vector<std::string>{"9091", "420248"}));
    EXPECT_EQ(parse_asteroid_list("12-10"), (std::vector<std::string>{"10", "11", "12"}));
    EXPECT_EQ(parse_asteroid_list("Ceres,2004 MN4"), (std::vector<std::string>{"Ceres", "2004 MN4"}));
    EXPECT_TRUE(parse_asteroid_list("").empty());
}

TEST(PipelineInputs, AsteroidListReadsAFile) {
    const auto path = std::filesystem::temp_directory_path() / "pipeline_ids.txt";
    std::ofstream(path) << "9091\n\n5-6\n";
    EXPECT_EQ(parse_asteroid_list("@" + path.string()), (std::vector<std::string>{"9091", "5", "6"}));
    std::filesystem::remove(path);
}

TEST(PipelineInputs, MissingAsteroidListFileIsAnError) {
    EXPECT_THROW((void)parse_asteroid_list("@/nonexistent/pipeline_ids.txt"), std::runtime_error);
}

TEST(PipelineInputs, EpochAcceptsCalendarJdAndMjd) {
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("2026-12-12"), 2461386.5);
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("2026 12 12.5"), 2461387.0);
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("jd:2461386.5"), 2461386.5);
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("mjd:61386"), 2461386.5);
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("61386"), 2461386.5);
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("  "), 0.0);
}

TEST(PipelineInputs, EpochKeepsTheTimeOfDay) {
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("2026-12-24 12:00"), 2461399.0);
    EXPECT_DOUBLE_EQ(parse_epoch_to_jd("2026-12-24T18:00:00"), 2461399.25);
    EXPECT_NEAR(parse_epoch_to_jd("2026-12-24 06:30:36"), 2461398.5 + (6.0 + 30.0 / 60 + 36.0 / 3600) / 24.0, 1e-9);
    EXPECT_THROW((void)parse_epoch_to_jd("2026-12-24 25:00"), std::runtime_error);
}

TEST(PipelineInputs, StarSelectionIsAFileOrASourceId) {
    EXPECT_TRUE(parse_star_selection("").star_file.empty());
    const StarSelection by_id = parse_star_selection("4117364233389858816");
    ASSERT_TRUE(by_id.source_id.has_value());
    EXPECT_EQ(*by_id.source_id, "4117364233389858816");
    EXPECT_EQ(parse_star_selection(kEq1WithCovariance).star_file, kEq1WithCovariance);
    EXPECT_THROW((void)parse_star_selection("no-such-file.csv"), std::runtime_error);
}

TEST(PipelineInputs, TimeWindowSpansTheDuration) {
    const TimeWindow window = TimeWindow::from_jd(2461386.5, 2.0);
    EXPECT_NEAR(window.end.jd() - window.start.jd(), 2.0, 1e-9);
}

TEST(PipelineOrbit, Eq1GivesElementsCovarianceAndMagnitude) {
    const LoadedOrbit orbit = load_orbit_eq1(kEq1WithCovariance);
    EXPECT_NEAR(orbit.elements.a.to_au(), 3.17547, 1e-4);
    EXPECT_NEAR(orbit.elements.epoch.mjd(), 61000.0, 0.01);  // TT -> TDB differs by < 2 ms
    ASSERT_TRUE(orbit.covariance_au_day.has_value());
    EXPECT_GT((*orbit.covariance_au_day)(0, 0), 0.0);
    ASSERT_TRUE(orbit.h_and_g.has_value());
    EXPECT_DOUBLE_EQ(orbit.h_and_g->first, 13.29);
    EXPECT_DOUBLE_EQ(orbit.h_and_g->second, 0.15);
}

TEST(PipelineOrbit, OfflineMissingEq1IsAnError) {
    OfflineGuard offline;
    OrbitFiles files;
    files.is_offline = true;
    EXPECT_THROW((void)load_local_orbit("17030", files), std::runtime_error);
    files.elements_dir = "/nonexistent";
    EXPECT_THROW((void)load_local_orbit("17030", files), std::runtime_error);
}

TEST(PipelineOrbit, OnlineMissingEq1FallsBackToHorizons) {
    OrbitFiles files;
    files.elements_dir = "/nonexistent";
    EXPECT_FALSE(load_local_orbit("17030", files).has_value());
}

TEST(PipelineOrbit, SingleEq1IsUsedForTheAsteroid) {
    OrbitFiles files;
    files.single_eq1 = kEq1WithCovariance;
    EXPECT_EQ(files.path_for("anything"), kEq1WithCovariance);
    EXPECT_TRUE(files.is_eq1_mandatory());
    EXPECT_TRUE(load_local_orbit("17030", files).has_value());
}

TEST(PipelineOrbit, RefineWithoutObservationsKeepsTheOrbit) {
    const LoadedOrbit orbit = load_orbit_eq1(kEq1WithCovariance);
    EXPECT_FALSE(refine_orbit(orbit, "/nonexistent/17030.rwo", AstDynConfig{}).has_value());
}

TEST(PipelineOrbit, FailedFitSaysSoAndKeepsTheOrbit) {
    const LoadedOrbit orbit = load_orbit_eq1(kEq1WithCovariance);
    const LoadedOrbit used =
        fitted_or_given_orbit(orbit, "/nonexistent/17030.rwo", AstDynConfig{});
    EXPECT_TRUE(used.fit.is_fit_requested);
    EXPECT_FALSE(used.fit.is_fitted);
    EXPECT_NE(used.fit.fit_failure.find("osservazioni assenti"),
              std::string::npos);
    EXPECT_EQ(used.source, orbit.source);
}

TEST(PipelinePhysics, OfflineTakesEverythingFromLocalSources) {
    OfflineGuard offline;
    io::HorizonsClient horizons;
    io::AsteroidInfo info;
    info.name = "Test";
    info.diameter_km = 12.5;
    info.diameter_error_km = 0.4;
    const PhysicsSources sources{&info, std::make_pair(13.29, 0.15), true};
    const AsteroidPhysics body = resolve_asteroid_physics("17030", sources, horizons);
    EXPECT_EQ(body.name, "Test");
    EXPECT_DOUBLE_EQ(body.diameter_km, 12.5);
    EXPECT_DOUBLE_EQ(body.diameter_sigma_km, 0.4);
    EXPECT_DOUBLE_EQ(body.h_mag, 13.29);
}

TEST(PipelinePhysics, OfflineIncompleteDataIsAnError) {
    OfflineGuard offline;
    io::HorizonsClient horizons;
    io::AsteroidInfo info;
    info.diameter_km = 12.5;
    EXPECT_THROW((void)resolve_asteroid_physics("17030", PhysicsSources{&info, std::nullopt, true}, horizons),
                 std::runtime_error);
    EXPECT_THROW((void)resolve_asteroid_physics("99999999", PhysicsSources{nullptr, std::make_pair(13.0, 0.15), true},
                                                horizons),
                 std::runtime_error);
}

TEST(PipelineUncertainty, Eq1CovarianceFileCarriesItsState) {
    const FallbackCovariance fallback = read_covariance_file(kEq1WithCovariance);
    ASSERT_TRUE(fallback.state.has_value());
    EXPECT_GT(fallback.covariance_au_day(0, 0), 0.0);
    const LoadedOrbit orbit = load_orbit_eq1(kEq1WithCovariance);
    EXPECT_TRUE(fallback.covariance_au_day.isApprox(*orbit.covariance_au_day, 1e-12));
}

TEST(PipelineUncertainty, Eq1CovarianceStateUsesTheSunGmInSi) {
    const FallbackCovariance fallback =
        read_covariance_file(kEq1WithCovariance);
    ASSERT_TRUE(fallback.state.has_value());
    EXPECT_DOUBLE_EQ(fallback.state->gm.to_m3_s2(),
                     physics::GravitationalParameter::sun().to_m3_s2());
}

TEST(PipelineFilters, ObserverFilterKeepsNearbyPaths) {
    const std::vector<Candidate> candidates = {candidate_centred_at(45.0, 10.0, 1),
                                               candidate_centred_at(-30.0, 150.0, 2)};
    const auto near = filter_near_observer(candidates, 43.0, 12.0);
    ASSERT_EQ(near.size(), 1u);
    EXPECT_EQ(near[0].star.source_id, 1);
    EXPECT_EQ(filter_near_observer(candidates, 43.0, 12.0, 1.0).size(), 0u);
}

TEST(PipelineFilters, KeepStarSelectsBySourceId) {
    const std::vector<Candidate> candidates = {candidate_centred_at(0, 0, 11), candidate_centred_at(0, 0, 22)};
    const auto kept = keep_star(candidates, "22");
    ASSERT_EQ(kept.size(), 1u);
    EXPECT_EQ(kept[0].star.source_id, 22);
}

TEST(PipelineExport, PositionalDesignationMatchesOccult4) {
    // Reference from an Occult4 prediction: RA rounds, Dec truncates.
    EXPECT_EQ(positional_star_designation(17.89358196, -21.78915475), "J175336.90-214720.9");
}

TEST(PipelineExport, EmptyEventFileIsWritten) {
    const auto path = std::filesystem::temp_directory_path() / "pipeline_out" / "empty.xml";
    EXPECT_TRUE(write_occelmnt_xml({}, path.string()));
    EXPECT_TRUE(std::filesystem::exists(path));
    std::filesystem::remove_all(path.parent_path());
}

TEST(PipelineExport, EmptyJsonFileIsWrittenOnItsOwn) {
    const auto path = std::filesystem::temp_directory_path() / "pipeline_out_json" / "empty.json";
    EXPECT_TRUE(write_events_json({}, path.string()));
    EXPECT_TRUE(std::filesystem::exists(path));
    std::filesystem::remove_all(path.parent_path());
}

TEST(PipelineExport, KmlHasOnePlacemarkPerPath) {
    const auto path = std::filesystem::temp_directory_path() / "pipeline_out_kml" / "paths.kml";
    write_paths_kml({MapEntry{ShadowPath{}, "9091 - 1"}, MapEntry{ShadowPath{}, "420248 - 2"}}, path.string());
    std::string text;
    {
        // Closed before remove_all: Windows cannot delete a file that is still open.
        std::ifstream file(path);
        text.assign(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    }
    EXPECT_NE(text.find("9091 - 1"), std::string::npos);
    EXPECT_NE(text.find("420248 - 2"), std::string::npos);
    std::filesystem::remove_all(path.parent_path());
}

/// A path under a regular file cannot be created: the map writers must say so,
/// as the XML and JSON writers do (ioccultcalc then exits with 1).
TEST(PipelineExport, MapWritersReportAFileThatCannotBeWritten) {
    const auto directory = std::filesystem::temp_directory_path() / "pipeline_out_maps";
    std::filesystem::create_directories(directory);
    const auto blocker = directory / "not_a_directory";
    { std::ofstream touch(blocker); }
    const std::vector<MapEntry> entries{MapEntry{ShadowPath{}, "9091 - 1"}};
    EXPECT_TRUE(write_paths_kml(entries, (directory / "paths.kml").string()));
    EXPECT_TRUE(write_map_svg(entries, (directory / "map.svg").string(), MapView{}, nullptr));
    EXPECT_FALSE(write_paths_kml(entries, (blocker / "paths.kml").string()));
    EXPECT_FALSE(write_map_svg(entries, (blocker / "map.svg").string(), MapView{}, nullptr));
    EXPECT_FALSE(write_occelmnt_xml({}, (blocker / "events.xml").string()));
    EXPECT_FALSE(write_events_json({}, (blocker / "events.json").string()));
    std::filesystem::remove_all(directory);
}

/// The XML ends its lines with CR LF and the JSON with LF on every system, so the
/// files are the same byte for byte on Windows, Linux and macOS (text mode on
/// Windows wrote CR CR LF in the XML and CR LF in the JSON).
TEST(PipelineExport, XmlAndJsonLineEndingsDoNotDependOnTheSystem) {
    const auto directory = std::filesystem::temp_directory_path() / "pipeline_out_eol";
    const auto read_bytes = [](const std::filesystem::path& file) {
        std::ifstream in(file, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    };
    ASSERT_TRUE(write_occelmnt_xml({}, (directory / "events.xml").string()));
    ASSERT_TRUE(write_events_json({}, (directory / "events.json").string()));
    const std::string xml = read_bytes(directory / "events.xml");
    const std::string json = read_bytes(directory / "events.json");
    ASSERT_NE(xml.find("\r\n"), std::string::npos);
    EXPECT_EQ(xml.find("\r\r"), std::string::npos);
    for (std::size_t i = xml.find('\n'); i != std::string::npos; i = xml.find('\n', i + 1))
        EXPECT_TRUE(i > 0 && xml[i - 1] == '\r');
    EXPECT_EQ(json.find('\r'), std::string::npos);
    std::filesystem::remove_all(directory);
}

TEST(PipelineExport, PrefetchNeverAsksTheArchiveForAStarList) {
    catalog::Star star;
    star.source_id = 3363101199707149440;
    use_star_list({star});
    EXPECT_EQ(prefetch_star_photometry({candidate_centred_at(0.0, 0.0, star.source_id)}), 0u);
    EXPECT_EQ(prefetch_star_errors({candidate_centred_at(0.0, 0.0, star.source_id)}), 0u);
    shutdown_stars();
}

/**
 * @file test_mpc_client.cpp
 * @brief MPCClient on real answers of the Minor Planet Center saved on
 *        2026-12-13 (tests/data/mpc), served through file:// URLs, and the
 *        orbit refined with the observations it downloads.
 */

#include <gtest/gtest.h>

#include <astdyn/io/MPCClient.hpp>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/observations/MPCReader.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <astdyn/observations/ReportedUncertainties.hpp>
#include <astdyn/pipeline/Orbit.hpp>
#include <astdyn/pipeline/WeightTableUpdate.hpp>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include "test_data_path.hpp"

using namespace astdyn;
namespace fs = std::filesystem;

namespace {

/// Observations of (820987) and stations in the saved answers, counted with
/// grep.
constexpr std::size_t kObservationCount = 138;
constexpr std::size_t kObservatoryCount = 2745;
/// (841783), saved with its ADES fields (only those the fit reads kept):
/// 107 observations, 33 of them with both rmsRA and rmsDec.
constexpr std::size_t kReportedCount = 33;

std::string fixture(const std::string& name) {
    return astdyn::testing::test_data_file("mpc/" + name);
}

std::string file_url(const std::string& path) {
    const std::string generic = fs::absolute(path).generic_string();
    return (generic.front() == '/' ? "file://" : "file:///") + generic;
}

io::MPCClient client_with(const std::string& observations,
                          const std::string& observatories = "ObsCodes.txt") {
    io::MPCServices services;
    services.observations_url = file_url(fixture(observations));
    services.observatories_url = file_url(fixture(observatories));
    return io::MPCClient(services);
}

std::string content_of(const fs::path& path) {
    std::ifstream file(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(file), {}};
}

struct OfflineGuard {
    OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::On); }
    ~OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::Off); }
};

/// A folder of its own for every test, removed at the end.
class MpcClientTest : public ::testing::Test {
protected:
    void SetUp() override {
        ASSERT_FALSE(fixture("get_obs_820987.json").empty());
        const auto* test =
            ::testing::UnitTest::GetInstance()->current_test_info();
        folder = fs::temp_directory_path() /
                 (std::string("astdyn_mpc_") + test->name());
        fs::remove_all(folder);
    }
    void TearDown() override { fs::remove_all(folder); }

    fs::path folder;
};

}  // namespace

TEST_F(MpcClientTest, SavesTheObservationsOfAnObject) {
    const fs::path path = folder / "obs" / "820987.mpc";
    const auto count = client_with("get_obs_820987.json")
                           .save_observations("820987", path.string());
    ASSERT_TRUE(count.has_value());
    EXPECT_EQ(*count, kObservationCount);
    EXPECT_TRUE(content_of(path).starts_with("~0qHj"));
}

TEST_F(MpcClientTest, SavesTheReportedUncertaintiesNextToTheObservations) {
    const fs::path path = folder / "obs" / "841783.mpc";
    ASSERT_TRUE(client_with("get_obs_841783_ades.json")
                    .save_observations("841783", path.string())
                    .has_value());
    const auto reports = observations::read_reported_uncertainties(
        (folder / "obs" / "841783.rms").string());
    EXPECT_EQ(reports.size(), kReportedCount);
    auto saved = observations::MPCReader::readFile(path.string());
    EXPECT_EQ(observations::apply_reported_uncertainties(saved, reports),
              kReportedCount);
}

TEST_F(MpcClientTest, AnswerWithoutAdesFieldsWritesNoUncertainties) {
    const fs::path path = folder / "820987.mpc";
    ASSERT_TRUE(client_with("get_obs_820987.json")
                    .save_observations("820987", path.string())
                    .has_value());
    EXPECT_FALSE(fs::exists(folder / "820987.rms"));
}

TEST_F(MpcClientTest, KeepsOnlyTheObservationsSinceADate) {
    const auto since = time::EpochUTC::from_mjd(60849.0);  // 2025-06-23
    const auto client = client_with("get_obs_820987.json");
    const auto all = client.fetch_observations("820987");
    const auto recent = client.fetch_observations("820987", since);
    ASSERT_TRUE(all.has_value());
    ASSERT_TRUE(recent.has_value());
    ASSERT_FALSE(recent->empty());
    EXPECT_LT(recent->size(), all->size());
    for (const auto& observation : *recent)
        EXPECT_GE(observation.time.mjd(), since.mjd());
}

TEST_F(MpcClientTest, UnknownObjectIsAnErrorAndWritesNothing) {
    const fs::path path = folder / "nothing.mpc";
    const auto count = client_with("get_obs_unknown.json")
                           .save_observations("nothing", path.string());
    ASSERT_FALSE(count.has_value());
    EXPECT_EQ(count.error(), io::MPCError::TargetNotFound);
    EXPECT_FALSE(fs::exists(path));
}

TEST_F(MpcClientTest, NoAnswerIsANetworkError) {
    io::MPCServices services;
    services.observations_url = "file:///nonexistent/answer.json";
    const auto records = io::MPCClient(services).fetch_records("1");
    ASSERT_FALSE(records.has_value());
    EXPECT_EQ(records.error(), io::MPCError::NetworkError);
}

// The list is readable by the database, and the previous one is kept.
TEST_F(MpcClientTest, UpdatesTheObservatoryList) {
    const fs::path path = folder / "ObsCodes.txt";
    const auto client = client_with("get_obs_820987.json");
    for (int run = 0; run < 2; ++run) {
        const auto count = client.update_observatories(path.string());
        ASSERT_TRUE(count.has_value());
        EXPECT_EQ(*count, kObservatoryCount);
    }
    EXPECT_TRUE(fs::exists(path.string() + ".bak"));
    EXPECT_GT(observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
                  path.string()),
              0u);
}

// Any answer that is not the whole list leaves the file in use as it was.
TEST_F(MpcClientTest, AnAnswerThatIsNotTheListLeavesTheOldFile) {
    const fs::path path = folder / "ObsCodes.txt";
    fs::create_directories(folder);
    const std::string real_list = content_of(fixture("ObsCodes.txt"));
    const std::string truncated = real_list.substr(0, real_list.size() / 2);
    std::ofstream(folder / "truncated.txt", std::ios::binary) << truncated;
    std::ofstream(path, std::ios::binary) << real_list;
    io::MPCServices services;
    services.observatories_url = file_url((folder / "truncated.txt").string());
    const auto count =
        io::MPCClient(services).update_observatories(path.string());
    ASSERT_FALSE(count.has_value());
    EXPECT_EQ(count.error(), io::MPCError::ParsingError);
    EXPECT_EQ(content_of(path), real_list);
}

TEST_F(MpcClientTest, OfflineModeForbidsBothServices) {
    const OfflineGuard offline;
    const auto client = client_with("get_obs_820987.json");
    const std::string path = (folder / "file").string();
    EXPECT_THROW((void)client.save_observations("820987", path),
                 io::OfflineModeError);
    EXPECT_THROW((void)client.update_observatories(path),
                 io::OfflineModeError);
    EXPECT_FALSE(fs::exists(folder));
}

// AstDyS orbit of (820987) at MJD 61200, its .rwo (last observation
// 2025-06-22) and the MPC observations made since then.
TEST_F(MpcClientTest, OrbitRefinedWithNewObservationsIsItaloccult) {
    const std::string astdys_rwo = astdyn::testing::test_data_file("820987.rwo");
    ASSERT_FALSE(astdys_rwo.empty());
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        fixture("ObsCodes.txt"));
    fs::create_directories(folder);
    const std::string rwo = (folder / "820987.rwo").string();
    fs::copy_file(astdys_rwo, rwo);
    const auto orbit = pipeline::load_orbit_eq1(fixture("820987.eq1"));
    // No Gaia file beside the .rwo, and no archive: the test stays off line.
    AstDynConfig config;
    config.fit_gaia_fpr = GaiaFprSource::COMPANION;
    const auto on_rwo_only = pipeline::refine_orbit(orbit, rwo, config);
    ASSERT_TRUE(client_with("get_obs_820987.json")
                    .save_observations("820987",
                                       (folder / "820987.mpc").string())
                    .has_value());
    const auto on_both = pipeline::refine_orbit(orbit, rwo, config);
    const auto fitted = pipeline::fit_observations(rwo, config);
    EXPECT_GT(fitted.size(), observations::RWOReader::readFile(rwo).size());
    ASSERT_TRUE(on_rwo_only.has_value());
    ASSERT_TRUE(on_both.has_value());
    EXPECT_EQ(orbit.source, "AstDyn");
    EXPECT_EQ(on_rwo_only->source, "AstDyn");
    EXPECT_EQ(on_both->source, "ITALOccult");
}

// A Gaia FPR file cut short (no epoch_utc column): the fit fails, the given
// orbit is used and the record says why; a fit that works says what it used.
TEST_F(MpcClientTest, FitWithTruncatedGaiaFileIsReportedAsFailed) {
    const std::string astdys_rwo = astdyn::testing::test_data_file("820987.rwo");
    ASSERT_FALSE(astdys_rwo.empty());
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        fixture("ObsCodes.txt"));
    fs::create_directories(folder);
    const std::string rwo = (folder / "820987.rwo").string();
    fs::copy_file(astdys_rwo, rwo);
    const auto orbit = pipeline::load_orbit_eq1(fixture("820987.eq1"));
    AstDynConfig config;
    config.fit_gaia_fpr = GaiaFprSource::COMPANION;
    const auto fitted = pipeline::fitted_or_given_orbit(orbit, rwo, config);
    EXPECT_TRUE(fitted.fit.is_fitted);
    EXPECT_FALSE(fitted.fit.has_gaia_fpr);
    EXPECT_GT(fitted.fit.observation_count, 0);
    std::ofstream((folder / "820987_gaia_fpr.csv").string())
        << "solution_id,source_id,denomination,transit_id,observation_id,"
           "number_mp,epoch\n1,2,x,3,4,820987,1.0\n";
    const auto failed = pipeline::fitted_or_given_orbit(orbit, rwo, config);
    EXPECT_TRUE(failed.fit.is_fit_requested);
    EXPECT_FALSE(failed.fit.is_fitted);
    EXPECT_NE(failed.fit.fit_failure.find("epoch_utc"), std::string::npos);
    EXPECT_DOUBLE_EQ(failed.elements.a.to_au(), orbit.elements.a.to_au());
    EXPECT_FALSE(pipeline::refine_orbit(orbit, rwo, config).has_value());
}

// Residuals of the 138 MPC observations of (820987) for its AstDyS orbit,
// counted in a station weight table; the same file again adds nothing.
TEST_F(MpcClientTest, WeightTableCountsEveryObservationOnce) {
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(
        fixture("ObsCodes.txt"));
    const std::string mpc = (folder / "820987.mpc").string();
    ASSERT_TRUE(client_with("get_obs_820987.json")
                    .save_observations("820987", mpc)
                    .has_value());
    const auto orbit = pipeline::load_orbit_eq1(fixture("820987.eq1"));
    observations::StationWeightTable table;
    const pipeline::WeightTableSource source{"820987", mpc};
    EXPECT_EQ(pipeline::add_to_weight_table(table, source, orbit, {}),
              kObservationCount);
    EXPECT_GT(table.residual_count(), kObservationCount / 2);
    EXPECT_EQ(pipeline::add_to_weight_table(table, source, orbit, {}), 0u);
}

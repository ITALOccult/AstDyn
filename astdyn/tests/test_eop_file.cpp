/**
 * @file test_eop_file.cpp
 * @brief Which Earth orientation file is used, and when its absence is an error.
 *
 * Regression (H. Pavlov, OccultWatcher Cloud, 2026-12-12): with --off-line-mode
 * a missing $ASTDYN_EOP_FILE left the run on the built-in yearly table, with
 * exit code 0; and the default path, built from HOME only, was never found by a
 * normal Windows process, which has USERPROFILE instead.
 */

#include <gtest/gtest.h>
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/pipeline/Session.hpp>
#include <astdyn/time/TimeScale.hpp>

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include "scoped_environment.hpp"
#include "test_data_path.hpp"
#include "unique_temp_folder.hpp"

using namespace astdyn;
using astdyn::testing::ScopedEnvironment;
namespace fs = std::filesystem;

namespace {

constexpr const char* EOP_VARIABLE = "ASTDYN_EOP_FILE";
constexpr double EXTRACT_MJD = 61398.0;
constexpr double EXTRACT_DUT1_S = -0.1138604;  // finals2000A_extract.all

/// A working folder; every test starts from the built-in table and leaves it.
class EopFile : public ::testing::Test {
protected:
    void SetUp() override {
        fs::remove_all(folder_);
        fs::create_directories(folder_);
        time::load_dut1_data("");
    }
    void TearDown() override {
        time::load_dut1_data("");
        io::set_offline_mode(astdyn::core::Switch::Off);
        fs::remove_all(folder_);
    }

    std::string write(const std::string& name, const std::string& text) const {
        const fs::path path = folder_ / name;
        std::ofstream(path) << text;
        return path.generic_string();
    }

    /// A home directory that holds the extract where the default path points.
    std::string home_with_eop_file() const {
        const fs::path iers = folder_ / "home" / ".ioccultcalc" / "iers";
        fs::create_directories(iers);
        fs::copy_file(extract_, iers / "finals2000A.all");
        return (folder_ / "home").generic_string();
    }

    std::string missing() const { return (folder_ / "missing.all").generic_string(); }

    const fs::path folder_ = astdyn::testing::unique_temp_folder("astdyn_eop_file");
    const std::string extract_ = astdyn::testing::test_data_file("finals2000A_extract.all");
};

void expect_extract_in_use() { EXPECT_NEAR(time::get_dut1(EXTRACT_MJD), EXTRACT_DUT1_S, 1e-7); }

}  // namespace

TEST_F(EopFile, MissingFileOfTheVariableIsAnErrorThatNamesIt) {
    const ScopedEnvironment variable(EOP_VARIABLE, missing());
    try {
        time::require_eop_file();
        FAIL() << "no error for a missing file";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find(missing()), std::string::npos) << e.what();
    }
}

TEST_F(EopFile, FileWithoutValuesIsAnError) {
    EXPECT_THROW(time::require_eop_file(write("empty.all", "")), std::runtime_error);
    EXPECT_THROW(time::require_eop_file(write("page.all", "<html>not found</html>\n")), std::runtime_error);
    EXPECT_THROW(time::require_eop_file(folder_.generic_string()), std::runtime_error);
}

TEST_F(EopFile, FileAlreadyLoadedIsAccepted) {
    const ScopedEnvironment variable(EOP_VARIABLE, missing());
    ASSERT_TRUE(time::load_dut1_data(extract_));
    EXPECT_NO_THROW(time::require_eop_file());
    expect_extract_in_use();
}

TEST_F(EopFile, DefaultPathUsesUserProfileWhenHomeIsUnset) {
    const ScopedEnvironment variable(EOP_VARIABLE, std::nullopt);
    const ScopedEnvironment home("HOME", std::nullopt);
    const ScopedEnvironment profile("USERPROFILE", home_with_eop_file());
    ASSERT_NO_THROW(time::require_eop_file());
    expect_extract_in_use();
}

TEST_F(EopFile, EmptyVariableMeansTheDefaultPath) {
    const ScopedEnvironment variable(EOP_VARIABLE, "");
    const ScopedEnvironment home("HOME", home_with_eop_file());
    ASSERT_NO_THROW(time::require_eop_file());
    expect_extract_in_use();
}

TEST_F(EopFile, ConfigurationKeyWinsOverTheVariable) {
    const ScopedEnvironment variable(EOP_VARIABLE, missing());
    const std::string config = write("eop.yaml", "earth_orientation:\n  file: \"" + fs::path(extract_).generic_string() + "\"\n");
    AstDynEngine engine;
    engine.load_config(config);
    expect_extract_in_use();
}

TEST_F(EopFile, MissingFileOfTheConfigurationKeyIsAnError) {
    const ScopedEnvironment variable(EOP_VARIABLE, extract_);
    const std::string config = write("eop.yaml", "earth_orientation:\n  file: \"" + missing() + "\"\n");
    AstDynEngine engine;
    EXPECT_THROW(engine.load_config(config), std::runtime_error);
}

TEST_F(EopFile, OfflineSessionRefusesTheBuiltInTable) {
    const ScopedEnvironment variable(EOP_VARIABLE, missing());
    pipeline::SessionOptions options;
    // A real kernel outside the working folder: the engine keeps the last DE
    // file open in its cache, and Windows cannot delete an open file.
    options.planetary_ephemeris_file =
        astdyn::testing::test_data_file("spk/type13_de440s.bsp");
    ASSERT_FALSE(options.planetary_ephemeris_file.empty());
    options.is_offline = true;
    try {
        pipeline::Session session(options);
        FAIL() << "the off-line session accepted the built-in table";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("Earth orientation"), std::string::npos) << e.what();
    }
}

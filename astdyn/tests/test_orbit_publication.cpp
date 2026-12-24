/**
 * @file test_orbit_publication.cpp
 * @brief A published .eq1 reads back as the orbit it was written from.
 */
#include <gtest/gtest.h>

#include <astdyn/io/CovarianceIO.hpp>
#include <astdyn/io/Eq1Writer.hpp>
#include <astdyn/AstDynEngineTypes.hpp>
#include <astdyn/orbit_determination/NongravColumns.hpp>
#include <astdyn/pipeline/OrbitPublication.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>

using namespace astdyn;
using namespace astdyn::pipeline;

namespace {

const std::string ASTDYS_EQ1 =
    std::string(ASTDYN_TEST_DATA_DIR) + "/../../data/17030.eq1";

/// One file per test: ctest -j runs the tests of this file in parallel.
std::string published_path() {
    const std::string test =
        testing::UnitTest::GetInstance()->current_test_info()->name();
    return (std::filesystem::temp_directory_path() /
            ("published_17030_" + test + ".eq1"))
        .string();
}

LoadedOrbit written_and_read(const LoadedOrbit& orbit) {
    const std::string path = published_path();
    std::ofstream(path) << published_eq1("17030", orbit, {"2026-12-20", "x"});
    return load_orbit_eq1(path);
}

}  // namespace

TEST(OrbitPublication, EquinoctialValuesAreThoseOfTheFile) {
    const auto file = io::CovarianceIO::read_eq1(ASTDYS_EQ1);
    const auto ours = astdys_orbit_of(load_orbit_eq1(ASTDYS_EQ1));
    for (int i = 0; i < 6; ++i)
        EXPECT_NEAR(ours.elements(i), file.elements(i),
                    1e-12 * std::max(1.0, std::abs(file.elements(i))));
    EXPECT_NEAR(ours.epoch_mjd_tt, file.epoch_mjd_tt, 1e-9);
    EXPECT_TRUE(ours.covariance.isApprox(file.covariance, 1e-8));
}

TEST(OrbitPublication, WrittenOrbitReadsBack) {
    const LoadedOrbit orbit = load_orbit_eq1(ASTDYS_EQ1);
    const LoadedOrbit back = written_and_read(orbit);
    EXPECT_NEAR(back.elements.a.to_au(), orbit.elements.a.to_au(), 1e-14);
    EXPECT_NEAR(back.elements.e, orbit.elements.e, 1e-14);
    EXPECT_NEAR(back.elements.i.to_rad(), orbit.elements.i.to_rad(), 1e-14);
    EXPECT_NEAR(back.elements.node.to_rad(), orbit.elements.node.to_rad(),
                1e-13);
    EXPECT_NEAR(back.elements.M.to_rad(), orbit.elements.M.to_rad(), 1e-12);
    EXPECT_NEAR(back.elements.epoch.mjd(), orbit.elements.epoch.mjd(), 1e-9);
    ASSERT_TRUE(back.covariance_au_day && orbit.covariance_au_day);
    EXPECT_TRUE(back.covariance_au_day->isApprox(*orbit.covariance_au_day,
                                                 1e-8));
    EXPECT_EQ(back.h_and_g, orbit.h_and_g);
}

TEST(OrbitPublication, PublishedOrbitKeepsItsSource) {
    LoadedOrbit orbit = load_orbit_eq1(ASTDYS_EQ1);
    EXPECT_EQ(orbit.source, DEFAULT_ORBIT_SOURCE);
    orbit.source = ITALOCCULT_ORBIT_SOURCE;
    EXPECT_EQ(written_and_read(orbit).source, ITALOCCULT_ORBIT_SOURCE);
}

TEST(OrbitPublication, CommentsSayWhatTheFitDid) {
    LoadedOrbit orbit = load_orbit_eq1(ASTDYS_EQ1);
    orbit.source = "ITALOccult";
    orbit.fit.observation_count = 3713;
    orbit.fit.rejected_count = 51;
    orbit.fit.rms_arcsec = 0.3166;
    orbit.fit.has_gaia_fpr = true;
    const std::string text =
        published_eq1("17030", orbit, {"2026-12-20T07:00Z", "italoccult"});
    EXPECT_NE(text.find("! ITALOccult orbit, fitted 2026-12-20T07:00Z "
                        "(fit.profile italoccult)"),
              std::string::npos);
    EXPECT_NE(text.find("observations 3713, rejected 51, RMS 0.317 arcsec, "
                        "Gaia FPR yes"),
              std::string::npos);
    EXPECT_NE(changelog_line(orbit, {"2026-12-20", "italoccult"}, nullptr)
                  .find("first version"),
              std::string::npos);
    const OrbitChange change{12.5, 3.25, 0.4, -1.5, 20.25};
    EXPECT_NE(changelog_line(orbit, {"2026-12-20", "italoccult"}, &change)
                  .find("change 12.5 km, 3.25 mm/s (0.4 sigma); a -1.500 km, "
                        "lambda +20.25 mas"),
              std::string::npos);
}

namespace {

const std::string NEOCC_BENNU =
    std::string(ASTDYN_TEST_DATA_DIR) + "/neocc/101955.eq0";

}  // namespace

TEST(OrbitPublication, OrbFitYarkovskyRecordsAreRead) {
    const auto bennu = io::CovarianceIO::read_eq1(NEOCC_BENNU);
    EXPECT_EQ(bennu.nongrav_model, 1);
    EXPECT_EQ(bennu.nongrav_solved, std::vector<int>{2});
    ASSERT_TRUE(bennu.yarkovsky_a2_au_d2());
    EXPECT_NEAR(*bennu.yarkovsky_a2_au_d2(), -4.60477011557138e-14, 1e-27);
    ASSERT_EQ(bennu.extended_covariance.rows(), 7);
    // The RMS record of the file: 2.40555E-06 for A2, in 1e-10 au/day^2.
    EXPECT_NEAR(std::sqrt(bennu.extended_covariance(6, 6)), 2.40555e-6,
                1e-11);
    EXPECT_NEAR(std::sqrt(bennu.covariance(0, 0)), 3.95959e-11, 1e-16);
}

TEST(OrbitPublication, OrbFitYarkovskyRecordsAreWrittenBack) {
    const auto bennu = io::CovarianceIO::read_eq1(NEOCC_BENNU);
    const auto path =
        (std::filesystem::temp_directory_path() / "bennu_written.eq1")
            .string();
    std::ofstream(path) << io::format_eq1("101955", bennu, {});
    const auto back = io::CovarianceIO::read_eq1(path);
    EXPECT_EQ(back.nongrav_model, 1);
    EXPECT_EQ(back.nongrav_values, bennu.nongrav_values);
    EXPECT_EQ(back.nongrav_solved, bennu.nongrav_solved);
    EXPECT_EQ(back.extended_covariance, bennu.extended_covariance);
    EXPECT_EQ(back.elements, bennu.elements);
}

TEST(OrbitPublication, NongravFitIsOffByDefault) {
    using namespace astdyn::orbit_determination::differential_correction;
    EXPECT_TRUE(astdyn::AstDynConfig{}.fit_nongrav_parameters.empty());
    EXPECT_EQ(nongrav_parameters_named("a1a2"), (std::vector<int>{1, 2}));
    EXPECT_THROW(nongrav_parameters_named("a4"), std::invalid_argument);
    EXPECT_TRUE(astdyn::AstDynConfig{}.fit_occultations_file.empty());
}

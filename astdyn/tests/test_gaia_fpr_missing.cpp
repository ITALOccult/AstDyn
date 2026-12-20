/**
 * @file test_gaia_fpr_missing.cpp
 * @brief An orbit fitted without the archive's Gaia FPR says so, and
 *        diffcorr.gaia_fpr_required turns that into an error.
 */

#include <gtest/gtest.h>

#include <astdyn/GaiaFprMerge.hpp>
#include <astdyn/astrometry/OccultationEvent.hpp>
#include <astdyn/io/OccultationJSONIO.hpp>

#include <filesystem>
#include <fstream>

using namespace astdyn;

namespace {

/// Off line and not cached: the provider has nothing.
const gaia_fpr::Provider NOTHING = [](int, const std::string&) {
    return std::optional<std::string>{};
};

std::string rwo_named(const std::string& stem) {
    const auto dir = std::filesystem::temp_directory_path() / "fpr_missing";
    std::filesystem::create_directories(dir);
    const auto path = (dir / (stem + ".rwo")).string();
    std::ofstream(path) << "\n";
    return path;
}

}  // namespace

TEST(GaiaFprMissing, NumberedAsteroidWithoutCacheIsMissing) {
    std::vector<observations::OpticalObservation> all;
    const auto result =
        gaia_fpr::merge(rwo_named("3930"), AstDynConfig{}, all, NOTHING);
    EXPECT_TRUE(result.is_missing);
    EXPECT_EQ(result.added_count, 0u);
}

TEST(GaiaFprMissing, NotWantedIsNotMissing) {
    std::vector<observations::OpticalObservation> all;
    AstDynConfig off;
    off.fit_gaia_fpr = GaiaFprSource::OFF;
    EXPECT_FALSE(
        gaia_fpr::merge(rwo_named("3930"), off, all, NOTHING).is_missing);
    AstDynConfig companion;
    companion.fit_gaia_fpr = GaiaFprSource::COMPANION;
    EXPECT_FALSE(gaia_fpr::merge(rwo_named("3930"), companion, all, NOTHING)
                     .is_missing);
    EXPECT_FALSE(gaia_fpr::merge(rwo_named("2016ER191"), AstDynConfig{}, all,
                                 NOTHING)
                     .is_missing);
}

TEST(GaiaFprMissing, RequiredMakesItAnError) {
    std::vector<observations::OpticalObservation> all;
    AstDynConfig config;
    config.fit_gaia_fpr_required = true;
    EXPECT_THROW((void)gaia_fpr::merge(rwo_named("3930"), config, all, NOTHING),
                 gaia_fpr::MissingGaiaFprError);
}

TEST(GaiaFprMissing, WarningIsInTheJson) {
    astrometry::OccultationEvent event;
    event.warnings = {"gaia_fpr_missing"};
    const std::string text = io::OccultationJSONIO::write_string({event});
    EXPECT_NE(text.find("\"warnings\""), std::string::npos);
    EXPECT_NE(text.find("gaia_fpr_missing"), std::string::npos);
}

TEST(GaiaFprMissing, NoWarningNoKey) {
    const std::string text =
        io::OccultationJSONIO::write_string({astrometry::OccultationEvent{}});
    EXPECT_EQ(text.find("\"warnings\""), std::string::npos);
}

/**
 * @file test_fit_profile.cpp
 * @brief fit.profile, the single diffcorr.* choices, the FitOptions of the
 *        pipeline API, and what each choice changes in the fit.
 */

#include <gtest/gtest.h>

#include <astdyn/AstDynEngine.hpp>
#include <astdyn/FitProfile.hpp>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/observations/GaiaSSOConstants.hpp>
#include <astdyn/orbit_determination/BlockNormalEquations.hpp>
#include <astdyn/orbit_determination/JackknifeCovariance.hpp>
#include <astdyn/pipeline/FitOptions.hpp>
#include <astdyn/pipeline/GaiaSizeSigma.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/pipeline/GaiaFprObservations.hpp>
#include <astdyn/pipeline/Orbit.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>

#include <unistd.h>

#include "../src/engine/ObservationTreatment.hpp"
#include "test_data_path.hpp"

using namespace astdyn;
using observations::NightWeightingModel;
using observations::OpticalObservation;
using orbit_determination::GroupWeightingMode;
using orbit_determination::ObservationResidual;

namespace {

namespace fs = std::filesystem;

/// A scratch folder for one test, removed with it. The process id keeps
/// apart the same folder of tests that ctest runs at the same time.
class ScratchDir {
public:
    explicit ScratchDir(const std::string& name)
        : path_(fs::temp_directory_path() /
                ("astdyn_fit_profile_" + name + "_" +
                 std::to_string(::getpid()))) {
        fs::remove_all(path_);
        fs::create_directories(path_);
    }
    ~ScratchDir() { fs::remove_all(path_); }
    [[nodiscard]] std::string file(const std::string& name) const {
        return (path_ / name).string();
    }

private:
    fs::path path_;
};

void write(const std::string& path, const std::string& text) {
    std::ofstream(path) << text;
}

/// The engine configuration after reading @p diffcorr_json as the
/// "diffcorr" block (and @p profile as fit.profile when not empty).
AstDynConfig config_from(const std::string& diffcorr_json,
                         const std::string& profile = "") {
    ScratchDir dir("config");
    const std::string fit =
        profile.empty() ? "" : R"("fit":{"profile":")" + profile + R"("},)";
    write(dir.file("conf.json"),
          "{" + fit + R"("diffcorr":{"enabled":true)" + diffcorr_json + "}}");
    AstDynEngine engine;
    engine.load_config(dir.file("conf.json"));
    return engine.config();
}

bool same_fit_choices(const AstDynConfig& a, const AstDynConfig& b) {
    return a.fit_gaia_fpr == b.fit_gaia_fpr &&
           a.fit_night_weighting == b.fit_night_weighting &&
           a.fit_station_floor == b.fit_station_floor &&
           a.fit_group_weighting == b.fit_group_weighting &&
           a.fit_jackknife_covariance == b.fit_jackknife_covariance &&
           a.fit_carpino_rejection == b.fit_carpino_rejection &&
           a.fit_carpino_keeps_gaia_fpr == b.fit_carpino_keeps_gaia_fpr &&
           a.fit_catalog_debiasing == b.fit_catalog_debiasing &&
           a.fit_station_weight_min == b.fit_station_weight_min &&
           a.fit_rkf78 == b.fit_rkf78 &&
           a.fit_gaia_light_deflection == b.fit_gaia_light_deflection;
}

OpticalObservation gaia_observation_at(double mjd) {
    OpticalObservation obs;
    obs.observatory_code = observations::GAIA_FPR_STATION;
    obs.time = time::EpochUTC::from_mjd(mjd);
    return obs;
}

}  // namespace

// ---------------------------------------------------------------- profiles

TEST(FitProfile, DefaultConfigurationIsTheItaloccultProfile) {
    AstDynConfig config;
    apply_fit_profile(FitProfile::LEGACY, config);
    apply_fit_profile(FitProfile::ITALOCCULT, config);
    EXPECT_TRUE(same_fit_choices(config, AstDynConfig{}));
    EXPECT_EQ(AstDynConfig{}.fit_gaia_fpr, GaiaFprSource::ARCHIVE);
    EXPECT_EQ(AstDynConfig{}.fit_night_weighting, NightWeightingModel::JPL);
    EXPECT_EQ(AstDynConfig{}.fit_catalog_debiasing, CatalogDebiasing::EGGL2020);
    EXPECT_TRUE(AstDynConfig{}.fit_jackknife_covariance);
    EXPECT_TRUE(AstDynConfig{}.fit_carpino_keeps_gaia_fpr);
    EXPECT_TRUE(AstDynConfig{}.fit_rkf78);
    EXPECT_TRUE(AstDynConfig{}.fit_gaia_light_deflection);
}

TEST(FitProfile, LegacyIsTheFitOfRelease421) {
    AstDynConfig config;
    apply_fit_profile(FitProfile::LEGACY, config);
    EXPECT_EQ(config.fit_gaia_fpr, GaiaFprSource::COMPANION);
    EXPECT_EQ(config.fit_night_weighting, NightWeightingModel::VERES_ON_INPUT);
    EXPECT_EQ(config.fit_group_weighting, GroupWeightingMode::OFF);
    EXPECT_EQ(config.fit_catalog_debiasing, CatalogDebiasing::FCCT14);
    EXPECT_FALSE(config.fit_jackknife_covariance);
    EXPECT_FALSE(config.fit_gaia_light_deflection);
    EXPECT_FALSE(config.fit_carpino_rejection);
    EXPECT_EQ(config.fit_station_weight_min,
              orbit_determination::STATION_FACTOR_MIN_LEGACY);
    EXPECT_FALSE(config.fit_rkf78);
}

TEST(FitProfile, NamesAndUnknownNames) {
    EXPECT_EQ(fit_profile_named("legacy"), FitProfile::LEGACY);
    EXPECT_EQ(name_of(fit_profile_named("italoccult")), "italoccult");
    EXPECT_THROW((void)fit_profile_named("jpl"), std::invalid_argument);
    EXPECT_THROW((void)gaia_fpr_source_named("yes"), std::invalid_argument);
}

TEST(FitProfile, ConfigurationProfileThenSingleKeysOverIt) {
    const AstDynConfig config =
        config_from(R"(,"night_weighting":"jpl")", "legacy");
    EXPECT_EQ(config.fit_profile, FitProfile::LEGACY);
    EXPECT_EQ(config.fit_night_weighting, NightWeightingModel::JPL);
    EXPECT_FALSE(config.fit_jackknife_covariance);
    EXPECT_EQ(config.fit_catalog_debiasing, CatalogDebiasing::FCCT14);
}

// -------------------------------------------------- one test per key

TEST(FitKeys, GaiaFpr) {
    EXPECT_EQ(config_from(R"(,"gaia_fpr":"off")").fit_gaia_fpr,
              GaiaFprSource::OFF);
    EXPECT_EQ(config_from(R"(,"gaia_fpr":"companion")").fit_gaia_fpr,
              GaiaFprSource::COMPANION);
}

TEST(FitKeys, GaiaFprCache) {
    EXPECT_EQ(config_from(R"(,"gaia_fpr_cache":"/data/gaia")")
                  .fit_gaia_fpr_cache_dir,
              "/data/gaia");
}

TEST(FitKeys, NightWeighting) {
    EXPECT_EQ(config_from(R"(,"night_weighting":"astdys")").fit_night_weighting,
              NightWeightingModel::ASTDYS);
}

TEST(FitKeys, StationFloor) {
    EXPECT_FALSE(config_from(R"(,"station_floor":false)").fit_station_floor);
}

TEST(FitKeys, StationWeightMin) {
    EXPECT_EQ(config_from(R"(,"station_weight_min":0.5)").fit_station_weight_min,
              0.5);
}

TEST(FitKeys, FitRkf78) {
    EXPECT_FALSE(config_from(R"(,"fit_rkf78":false)").fit_rkf78);
}

TEST(FitKeys, CatalogDebiasing) {
    EXPECT_EQ(config_from(R"(,"catalog_debiasing":"none")")
                  .fit_catalog_debiasing,
              CatalogDebiasing::NONE);
    const AstDynConfig with_file =
        config_from(R"(,"catalog_debiasing":"/tables/bias.dat")", "legacy");
    EXPECT_EQ(with_file.fit_catalog_debiasing, CatalogDebiasing::EGGL2020);
    EXPECT_EQ(with_file.fit_catalog_debiasing_file, "/tables/bias.dat");
}

TEST(FitKeys, Covariance) {
    EXPECT_FALSE(
        config_from(R"(,"covariance":"formal")").fit_jackknife_covariance);
}

TEST(FitKeys, ClusterCovarianceIsAChoiceNotTheDefault) {
    EXPECT_FALSE(AstDynConfig{}.fit_cluster_covariance);
    const AstDynConfig config = config_from(R"(,"covariance":"cr2")");
    EXPECT_TRUE(config.fit_cluster_covariance);
    EXPECT_FALSE(config.fit_jackknife_covariance);
    EXPECT_TRUE(pipeline::fit_options_of(config).covariance.is_cluster);
    EXPECT_FALSE(config_from("").fit_cluster_covariance);
}

TEST(FitKeys, JackknifeMinGroups) {
    EXPECT_EQ(config_from(R"(,"jackknife_min_groups":25)")
                  .fit_jackknife_min_groups,
              25);
}

TEST(FitKeys, OutlierRejection) {
    EXPECT_FALSE(
        config_from(R"(,"outlier_rejection":"ramp")").fit_carpino_rejection);
}

TEST(FitKeys, CarpinoKeepsGaia) {
    EXPECT_FALSE(config_from(R"(,"carpino_keeps_gaia":false)")
                     .fit_carpino_keeps_gaia_fpr);
}

TEST(FitKeys, GaiaLightDeflection) {
    EXPECT_FALSE(config_from(R"(,"gaia_light_deflection":false)")
                     .fit_gaia_light_deflection);
}

TEST(FitKeys, GaiaPhotocentreIsOnInItaloccultOffInLegacy) {
    EXPECT_TRUE(AstDynConfig{}.fit_gaia_photocentre);
    EXPECT_FALSE(
        config_from(R"(,"gaia_photocentre":false)").fit_gaia_photocentre);
    AstDynConfig config;
    apply_fit_profile(FitProfile::LEGACY, config);
    EXPECT_FALSE(config.fit_gaia_photocentre);
    apply_fit_profile(FitProfile::ITALOCCULT, config);
    EXPECT_TRUE(config.fit_gaia_photocentre);
}

TEST(FitKeys, GroupWeighting) {
    const AstDynConfig config = config_from(R"(,"group_weighting":"k_block")");
    EXPECT_EQ(config.fit_group_weighting, GroupWeightingMode::K_BLOCK);
}

// ------------------------------------------- what the choices change

TEST(FitBehaviour, StationWeightsNeverBelowTheirMinimum) {
    std::vector<ObservationResidual> residuals(
        2 * orbit_determination::STATION_WEIGHT_MIN_OBSERVATIONS);
    for (auto& r : residuals) {
        r.observatory_code = "F51";
        r.normalized_ra = r.normalized_dec = 0.1;
    }
    using orbit_determination::station_sigma_factors;
    EXPECT_EQ(station_sigma_factors(residuals).at("F51"), 1.0);
    EXPECT_EQ(station_sigma_factors(residuals, 0.5).at("F51"), 0.5);
}

TEST(FitBehaviour, CarpinoLeavesGaiaInOnlyWhenAsked) {
    std::vector<ObservationResidual> residuals(2);
    residuals[0].observatory_code = observations::GAIA_FPR_STATION;
    residuals[1].observatory_code = "F51";
    for (auto& r : residuals) r.chi_squared = 50.0;
    orbit_determination::differential_correction::flag_carpino_outliers(
        residuals, {},
        orbit_determination::differential_correction::GaiaFprRejection::EXEMPT);
    EXPECT_FALSE(residuals[0].outlier);
    EXPECT_TRUE(residuals[1].outlier);
    orbit_determination::differential_correction::flag_carpino_outliers(
        residuals, {},
        orbit_determination::differential_correction::GaiaFprRejection::
            ALLOWED);
    EXPECT_TRUE(residuals[0].outlier);
}

TEST(FitBehaviour, JackknifeMinGroupsChoosesFormalOrJackknife) {
    using namespace orbit_determination::differential_correction;
    std::mt19937 random(3);
    std::normal_distribution<double> normal(0.0, 1.0);
    DesignMatrix dm;
    dm.A = Eigen::MatrixXd::NullaryExpr(80, STATE_SIZE,
                                        [&] { return normal(random); });
    dm.b = Eigen::VectorXd::NullaryExpr(80, [&] { return normal(random); });
    dm.weights = Eigen::VectorXd::Constant(80, 1.0);
    for (int i = 0; i < 40; ++i) dm.groups.push_back(i % 8);
    const auto normal_of = [](const DesignMatrix& rows) {
        return normal_system(rows, {});
    };
    const Eigen::MatrixXd formal = normal_of(dm).matrix.inverse();
    EXPECT_LT((jackknife_covariance(dm, normal_of, 10) - formal).norm(),
              1e-12 * formal.norm());
    EXPECT_GT((jackknife_covariance(dm, normal_of, 8) - formal).norm(),
              1e-3 * formal.norm());
}

TEST(FitBehaviour, DebiasingNoneAddsBackTheFcct14Bias) {
    OpticalObservation obs;
    obs.ra = astrometry::RightAscension::from_deg(10.0);
    obs.dec = astrometry::Declination::from_deg(0.0);
    obs.catalog_bias_dec_arcsec = 0.5;
    AstDynConfig config;
    config.verbose = false;
    config.fit_batch_deweighting = false;
    config.fit_catalog_debiasing = CatalogDebiasing::FCCT14;
    const auto kept = observation_treatment::treated({obs}, config);
    EXPECT_DOUBLE_EQ(kept[0].dec.to_deg(), obs.dec.to_deg());
    config.fit_catalog_debiasing = CatalogDebiasing::NONE;
    const auto restored = observation_treatment::treated({obs}, config);
    EXPECT_NEAR((restored[0].dec.to_deg() - obs.dec.to_deg()) * 3600.0, 0.5,
                1e-9);
    EXPECT_EQ(restored[0].catalog_bias_dec_arcsec, 0.0);
}

TEST(FitBehaviour, MissingEgglTableKeepsFcct14) {
    OpticalObservation obs;
    obs.dec = astrometry::Declination::from_deg(5.0);
    obs.catalog_bias_dec_arcsec = 0.5;
    AstDynConfig config;
    config.verbose = false;
    config.fit_batch_deweighting = false;
    config.fit_catalog_debiasing_file = "/nonexistent/bias.dat";
    const auto treated = observation_treatment::treated({obs}, config);
    EXPECT_DOUBLE_EQ(treated[0].dec.to_deg(), obs.dec.to_deg());
}

// ------------------------------------------------------------ Gaia FPR

namespace {
/// The same file: on Windows the library joins paths with a backslash, the
/// test with '/', and both name the same file.
fs::path normal(const std::string& path) {
    return fs::path(path).lexically_normal();
}
}  // namespace

TEST(GaiaFprObservations, SourceDecidesWhichFileTheFitReads) {
    ScratchDir dir("sources");
    write(dir.file("316.rwo"), "");
    write(dir.file("316_gaia_fpr.csv"), "solution_id\n");
    AstDynConfig config;
    config.fit_gaia_fpr = GaiaFprSource::OFF;
    EXPECT_EQ(pipeline::fit_gaia_fpr_file(dir.file("316.rwo"), config), "");
    config.fit_gaia_fpr = GaiaFprSource::COMPANION;
    EXPECT_EQ(normal(pipeline::fit_gaia_fpr_file(dir.file("316.rwo"), config)),
              normal(dir.file("316_gaia_fpr.csv")));
    write(dir.file("317.rwo"), "");
    EXPECT_EQ(pipeline::fit_gaia_fpr_file(dir.file("317.rwo"), config), "");
}

TEST(GaiaFprObservations, OfflineUsesTheCacheOrGoesOnWithoutGaia) {
    ScratchDir dir("offline");
    write(dir.file("316.rwo"), "");
    AstDynConfig config;
    config.fit_gaia_fpr = GaiaFprSource::ARCHIVE;
    config.fit_gaia_fpr_cache_dir = dir.file("cache");
    io::set_offline_mode(astdyn::core::Switch::On);
    EXPECT_EQ(pipeline::fit_gaia_fpr_file(dir.file("316.rwo"), config), "");
    fs::create_directories(dir.file("cache"));
    write(dir.file("cache/316_gaia_fpr.csv"), "solution_id\n");
    EXPECT_EQ(normal(pipeline::fit_gaia_fpr_file(dir.file("316.rwo"), config)),
              normal(dir.file("cache/316_gaia_fpr.csv")));
    io::set_offline_mode(astdyn::core::Switch::Off);
}

TEST(GaiaFprObservations, FprReplacesTheSameGaiaTransitOnly) {
    std::vector<OpticalObservation> all = {gaia_observation_at(60000.25),
                                           gaia_observation_at(60001.0)};
    all.push_back(gaia_observation_at(60000.25));
    all.back().observatory_code = "F51";
    const std::vector<OpticalObservation> fpr = {
        gaia_observation_at(60000.25 + 1.0e-7)};
    EXPECT_EQ(pipeline::drop_gaia_fpr_duplicates(fpr, all), 1U);
    ASSERT_EQ(all.size(), 2U);
    EXPECT_DOUBLE_EQ(all[0].time.mjd(), 60001.0);
    EXPECT_EQ(all[1].observatory_code, "F51");
}

// ------------------------------------------------------ pipeline API

TEST(FitOptions, ProfilesRoundTripThroughTheEngineConfiguration) {
    const auto legacy = pipeline::FitOptions::of(FitProfile::LEGACY);
    EXPECT_FALSE(legacy.covariance.is_jackknife);
    EXPECT_EQ(legacy.debiasing.catalog, CatalogDebiasing::FCCT14);
    AstDynConfig config;
    pipeline::apply_fit_options(legacy, config);
    AstDynConfig expected;
    apply_fit_profile(FitProfile::LEGACY, expected);
    EXPECT_TRUE(same_fit_choices(config, expected));
    pipeline::apply_fit_options(pipeline::FitOptions{}, config);
    EXPECT_TRUE(same_fit_choices(config, AstDynConfig{}));
}

// ------------------------------------------- Gaia FPR, engine and pipeline

namespace {

/// Two Gaia FPR records of one transit, as the archive writes them.
constexpr const char* kTwoGaiaFprRecords =
    "transit_id,epoch_utc,ra,dec,ra_error_systematic,dec_error_systematic,"
    "ra_dec_correlation_systematic,ra_error_random,dec_error_random,"
    "ra_dec_correlation_random,x_gaia_geocentric,y_gaia_geocentric,"
    "z_gaia_geocentric,is_rejected\n"
    "7,1721.5,119.2,17.0,2.0,1.0,0.0,400.0,300.0,-0.99,0.0092,-0.0023,0.0002,false\n"
    "7,1721.6,119.2,17.0,2.0,1.0,0.0,400.0,300.0,-0.99,0.0092,-0.0023,0.0002,false\n";

/// (820987).rwo in @p dir and its Gaia FPR file in the cache dir/cache.
std::string rwo_with_cached_gaia_fpr(const ScratchDir& dir) {
    const std::string rwo = dir.file("820987.rwo");
    fs::copy_file(astdyn::testing::test_data_file("820987.rwo"), rwo);
    fs::create_directories(dir.file("cache"));
    write(dir.file("cache/820987_gaia_fpr.csv"), kTwoGaiaFprRecords);
    return rwo;
}

AstDynConfig archive_config(const ScratchDir& dir) {
    AstDynConfig config;
    config.verbose = false;
    config.fit_gaia_fpr = GaiaFprSource::ARCHIVE;
    config.fit_gaia_fpr_cache_dir = dir.file("cache");
    return config;
}

std::size_t gaia_fpr_count(const std::vector<OpticalObservation>& all) {
    return static_cast<std::size_t>(std::count_if(
        all.begin(), all.end(), [](const OpticalObservation& obs) {
            return obs.radec_covariance_arcsec2.has_value();
        }));
}

std::vector<double> sorted_mjd(const std::vector<OpticalObservation>& all) {
    std::vector<double> mjd;
    for (const auto& obs : all) mjd.push_back(obs.time.mjd());
    std::sort(mjd.begin(), mjd.end());
    return mjd;
}

}  // namespace

TEST(GaiaFprEngine, EngineFitsTheCachedGaiaFprObservations) {
    ScratchDir dir("engine_gaia");
    const std::string rwo = rwo_with_cached_gaia_fpr(dir);
    const std::size_t rwo_count = observations::RWOReader::readFile(rwo).size();
    AstDynEngine engine(archive_config(dir));
    engine.load_observations(rwo);
    EXPECT_EQ(engine.observations().size(), rwo_count + 2);
    EXPECT_EQ(gaia_fpr_count(engine.observations()), 2U);
}

TEST(GaiaFprEngine, EngineWithoutGaiaFprReadsTheRwoOnly) {
    ScratchDir dir("engine_no_gaia");
    const std::string rwo = rwo_with_cached_gaia_fpr(dir);
    AstDynConfig config = archive_config(dir);
    config.fit_gaia_fpr = GaiaFprSource::OFF;
    AstDynEngine engine(config);
    engine.load_observations(rwo);
    EXPECT_EQ(engine.observations().size(),
              observations::RWOReader::readFile(rwo).size());
    EXPECT_EQ(gaia_fpr_count(engine.observations()), 0U);
}

TEST(GaiaFprEngine, OfflineWithoutCacheTheEngineGoesOnWithoutGaia) {
    ScratchDir dir("engine_offline");
    const std::string rwo = rwo_with_cached_gaia_fpr(dir);
    fs::remove(dir.file("cache/820987_gaia_fpr.csv"));
    io::set_offline_mode(astdyn::core::Switch::On);
    AstDynEngine engine(archive_config(dir));
    engine.load_observations(rwo);
    io::set_offline_mode(astdyn::core::Switch::Off);
    EXPECT_EQ(engine.observations().size(),
              observations::RWOReader::readFile(rwo).size());
}

TEST(GaiaFprEngine, EngineAndPipelineFitTheSameObservations) {
    ScratchDir dir("engine_pipeline");
    const std::string rwo = rwo_with_cached_gaia_fpr(dir);
    const AstDynConfig config = archive_config(dir);
    AstDynEngine engine(config);
    engine.load_observations(rwo);
    const auto pipeline_observations = pipeline::fit_observations(rwo, config);
    EXPECT_EQ(sorted_mjd(engine.observations()),
              sorted_mjd(pipeline_observations));
    EXPECT_EQ(gaia_fpr_count(engine.observations()),
              gaia_fpr_count(pipeline_observations));
}

TEST(FitKeys, GaiaFprSizeFactorIsOffByDefault) {
    EXPECT_EQ(AstDynConfig{}.fit_gaia_fpr_size_factor, 0.0);
    EXPECT_EQ(config_from(R"(,"gaia_fpr_size_factor":0.05)")
                  .fit_gaia_fpr_size_factor,
              0.05);
    std::vector<OpticalObservation> all{gaia_observation_at(57000.0)};
    all.front().sigma_ra = all.front().sigma_dec =
        astrometry::Angle::from_arcsec(0.001);
    EXPECT_EQ(pipeline::widen_gaia_for_size(all, {}, AstDynConfig{}), 0u);
    EXPECT_EQ(all.front().sigma_ra.to_arcsec(), 0.001);
}

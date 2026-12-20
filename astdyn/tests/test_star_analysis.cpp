/**
 * @file test_star_analysis.cpp
 * @brief star::analyze and its pieces: options, quality verdict, El-Badry
 * inflation, the prediction's star covariance, diameters, the place with
 * its corrections and the reports.
 */

#include <gtest/gtest.h>

#include <astdyn/catalog/StarCsvReader.hpp>
#include <astdyn/core/IOCConfig.hpp>
#include <astdyn/io/OccultationXMLIO.hpp>
#include <astdyn/star/StarAnalysis.hpp>
#include <astdyn/star/StarAnalysisReport.hpp>

#include "../src/astrometry/OccultationStarPlace.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <sstream>
#include <stdexcept>

using namespace astdyn;
using namespace astdyn::star;

namespace {

constexpr double AU_M = 149597870700.0;

catalog::Star star_from(const std::string& csv) {
    std::istringstream input(csv);
    return catalog::read_gaia_star_csv(input, "test").front();
}

const std::string FULL_HEADER =
    "source_id,ra,dec,parallax,pmra,pmdec,ra_error,dec_error,parallax_error,"
    "pmra_error,pmdec_error,astrometric_params_solved,phot_g_mean_mag,ruwe";

catalog::Star full_star(double g_mag, double ruwe) {
    std::ostringstream row;
    row << FULL_HEADER << "\n1,287.94,-19.13,2.0,5.0,-3.0,0.02,0.02,0.03,"
        << "0.03,0.03,31," << g_mag << "," << ruwe << "\n";
    return star_from(row.str());
}

/// The Sun 1 AU along +x seen from an Earth at the origin.
class FixedProvider final : public StarDataProvider {
public:
    explicit FixedProvider(bool has_geometry) : has_geometry_(has_geometry) {}
    std::optional<ObserverGeometry> geometry(time::EpochTDB) const override {
        if (!has_geometry_) return std::nullopt;
        return ObserverGeometry{Eigen::Vector3d::Zero(),
                                Eigen::Vector3d(AU_M, 0.0, 0.0)};
    }
    catalog::Star with_formal_errors(const catalog::Star& s) const override {
        return s;
    }
    std::vector<ReferenceStar> reference_stars(
        const catalog::Star&) const override {
        return {{"Test REF 1", 287.94, -19.13, 2016.0, 10.0, {5.0, -3.0, 1.0}}};
    }

private:
    bool has_geometry_;
};

const AnalysisEpoch EPOCH{time::EpochTDB::from_jd(2461375.5), 3.0};

}  // namespace

TEST(StarOptionsTest, NamesRoundTripAndTyposThrow) {
    for (auto m : {LightDeflectionModel::none, LightDeflectionModel::star,
                   LightDeflectionModel::differential,
                   LightDeflectionModel::owc})
        EXPECT_EQ(light_deflection_model_named(name_of(m)), m);
    for (auto s : {DiameterSource::automatic, DiameterSource::csv,
                   DiameterSource::flame, DiameterSource::gspphot,
                   DiameterSource::none})
        EXPECT_EQ(diameter_source_named(name_of(s)), s);
    EXPECT_THROW((void)diameter_source_named("flam"), std::invalid_argument);
}

TEST(StarOptionsTest, DefaultsAreThoseOf431ButTheDeflection) {
    const StarAnalysisOptions options;
    EXPECT_TRUE(options.rotation_correction);
    EXPECT_EQ(options.light_deflection, LightDeflectionModel::occult);
    EXPECT_FALSE(options.gaia_error_inflation);
    EXPECT_TRUE(options.inflate_unreliable);
    EXPECT_EQ(options.diameter_source, DiameterSource::automatic);
    EXPECT_FALSE(options.catalog_comparison);
}

TEST(StarOptionsTest, LegacyProfileKeepsTheDeflectionOf431) {
    const auto path = std::filesystem::temp_directory_path() / "star_prof.yaml";
    core::IOCConfig config;
    std::ofstream(path) << "fit:\n  profile: italoccult\n";
    ASSERT_TRUE(config.load(path.string()));
    EXPECT_EQ(star_options_from(config).light_deflection,
              LightDeflectionModel::occult);
    std::ofstream(path) << "fit:\n  profile: legacy\n";
    ASSERT_TRUE(config.load(path.string()));
    EXPECT_EQ(star_options_from(config).light_deflection,
              LightDeflectionModel::star);
    std::ofstream(path) << "fit:\n  profile: legacy\n"
                           "star:\n  light_deflection: occult\n";
    ASSERT_TRUE(config.load(path.string()));
    EXPECT_EQ(star_options_from(config).light_deflection,
              LightDeflectionModel::occult);
    std::filesystem::remove(path);
}

TEST(StarOptionsTest, ConfigurationKeys) {
    const auto path = std::filesystem::temp_directory_path() / "star_opt.yaml";
    std::ofstream(path) << "star:\n  rotation_correction: false\n"
                           "  light_deflection: owc\n"
                           "  inflate_unreliable: false\n"
                           "  diameter_source: none\n";
    core::IOCConfig config;
    ASSERT_TRUE(config.load(path.string()));
    const auto options = star_options_from(config);
    EXPECT_FALSE(options.rotation_correction);
    EXPECT_EQ(options.light_deflection, LightDeflectionModel::owc);
    EXPECT_FALSE(options.inflate_unreliable);
    EXPECT_EQ(options.diameter_source, DiameterSource::none);
    std::filesystem::remove(path);
}

TEST(StarQualityTest, ThreeLevels) {
    EXPECT_EQ(star_quality(full_star(12.0, 1.0)).verdict,
              QualityVerdict::good);
    EXPECT_EQ(star_quality(full_star(12.0, 1.25)).verdict,
              QualityVerdict::caution);
    const auto bad = star_quality(full_star(12.0, 1.83));
    EXPECT_EQ(bad.verdict, QualityVerdict::unreliable);
    ASSERT_EQ(bad.reasons.size(), 1u);
    EXPECT_EQ(bad.reasons.front(), "RUWE 1.83 >= 1.4");
}

TEST(StarQualityTest, PositionOnlyDuplicatedAndUnknown) {
    auto star = full_star(12.0, 1.0);
    star.astrometric_params_solved = 3;
    EXPECT_EQ(star_quality(star).verdict, QualityVerdict::unreliable);
    star.astrometric_params_solved = 2;
    EXPECT_EQ(star_quality(star).verdict, QualityVerdict::unreliable);
    star.astrometric_params_solved = 95;
    EXPECT_EQ(star_quality(star).verdict, QualityVerdict::good);
    auto duplicated = full_star(12.0, 1.0);
    duplicated.details.multiplicity.duplicated_source = true;
    EXPECT_EQ(star_quality(duplicated).verdict, QualityVerdict::caution);
    const auto bare = star_from("source_id,ra,dec\n1,10,20\n");
    EXPECT_EQ(star_quality(bare).verdict, QualityVerdict::caution);
}

TEST(GaiaErrorInflationTest, ElBadryEquation16) {
    EXPECT_NEAR(gaia_error_inflation_factor(12.65),
                0.21 + 1.141 + 0.004 * 12.65 - 0.00062 * 12.65 * 12.65,
                1e-12);
    EXPECT_DOUBLE_EQ(gaia_error_inflation_factor(3.0),
                     gaia_error_inflation_factor(7.0));
    EXPECT_DOUBLE_EQ(gaia_error_inflation_factor(23.0),
                     gaia_error_inflation_factor(21.0));
}

TEST(PredictionStarCovarianceTest, GoodStarsAreUntouched) {
    const Eigen::Matrix2d gaia{{1e-18, 2e-19}, {2e-19, 3e-18}};
    const auto out =
        prediction_star_covariance(gaia, full_star(12.0, 1.0), {});
    ASSERT_TRUE(out);
    EXPECT_TRUE(*out == gaia);
    const auto caution =
        prediction_star_covariance(gaia, full_star(12.0, 1.3), {});
    EXPECT_TRUE(*caution == gaia);
}

TEST(PredictionStarCovarianceTest, UnreliableStarsAreInflated) {
    const Eigen::Matrix2d gaia{{1e-18, 2e-19}, {2e-19, 3e-18}};
    const auto star = full_star(12.0, 2.0);
    const double f = gaia_error_inflation_factor(12.0);
    EXPECT_TRUE(prediction_star_covariance(gaia, star, {})->isApprox(
        gaia * f * f));
    StarAnalysisOptions off;
    off.inflate_unreliable = false;
    EXPECT_TRUE(*prediction_star_covariance(gaia, star, off) == gaia);
}

TEST(PredictionStarCovarianceTest, PositionOnlyStarGetsItsPositionErrors) {
    auto star = full_star(15.0, 1.0);
    star.astrometric_params_solved = 3;
    const auto out = prediction_star_covariance(std::nullopt, star, {});
    ASSERT_TRUE(out);
    const double f = gaia_error_inflation_factor(15.0);
    const double sigma_rad = 0.02 / MAS_PER_RAD * f;
    EXPECT_NEAR((*out)(0, 0), sigma_rad * sigma_rad, 1e-30);
    EXPECT_EQ((*out)(0, 1), 0.0);
}

TEST(StarDiameterEstimateTest, MethodAndParallaxError) {
    const auto star = star_from(
        "source_id,ra,dec,parallax,parallax_error,radius_flame\n"
        "1,10,20,10,1,2.0\n");
    const auto d = star_diameter(star, DiameterSource::automatic);
    EXPECT_EQ(d.method, "flame");
    EXPECT_NEAR(d.error_mas, d.value_mas * 0.1, 1e-12);
    EXPECT_EQ(star_diameter(star, DiameterSource::csv).method, "none");
}

TEST(StarCsvDetailsTest, OptionalColumns) {
    const auto star = star_from(
        "source_id,ra,dec,non_single_star,duplicated_source,radial_velocity,"
        "diameter_error_mas\n1,10,20,3,True,-12.5,0.05\n");
    EXPECT_EQ(star.details.multiplicity.non_single_star, 3);
    EXPECT_EQ(star.details.multiplicity.duplicated_source, true);
    EXPECT_EQ(star.details.radial_velocity_km_s, -12.5);
    EXPECT_EQ(star.details.size.diameter_error_mas, 0.05);
    const auto plain = star_from("source_id,ra,dec\n1,10,20\n");
    EXPECT_FALSE(plain.details.multiplicity.duplicated_source);
}

TEST(StarAnalysisTest, FinalPlaceIsThePredictionsPlace) {
    const auto star = full_star(9.3, 1.0);
    const FixedProvider provider(true);
    const auto analysis = analyze({star, "test"}, {}, EPOCH, provider);
    const auto sky = star.predict_at(EPOCH.t, Eigen::Vector3d::Zero());
    const StarAnalysisOptions options;
    const auto expected = astrometry::occultation::corrected_place(
        sky, {star.g_mag, EPOCH.t.mjd(), Eigen::Vector3d(AU_M, 0.0, 0.0),
              3.0 * AU_M, options});
    EXPECT_DOUBLE_EQ(analysis.position.final_place.ra_deg,
                     expected.ra().to_deg());
    EXPECT_DOUBLE_EQ(analysis.position.final_place.dec_deg,
                     expected.dec().to_deg());
    ASSERT_EQ(analysis.position.corrections.size(), 3u);
    EXPECT_TRUE(analysis.position.corrections[0].is_applied);
    EXPECT_TRUE(analysis.position.corrections[1].is_applied);
    EXPECT_FALSE(analysis.position.corrections[2].is_applied);
}

TEST(StarAnalysisTest, RotationRowIsZeroForFaintStarsAndShownWhenOff) {
    const FixedProvider provider(true);
    const auto faint = analyze({full_star(14.0, 1.0), "t"}, {}, EPOCH, provider);
    EXPECT_EQ(faint.position.corrections[1].d_ra_cosdec_mas, 0.0);
    StarAnalysisOptions off;
    off.rotation_correction = false;
    const auto bright = analyze({full_star(9.0, 1.0), "t"}, off, EPOCH, provider);
    EXPECT_FALSE(bright.position.corrections[1].is_applied);
    EXPECT_GT(std::hypot(bright.position.corrections[1].d_ra_cosdec_mas,
                         bright.position.corrections[1].d_dec_mas),
              0.1);
}

TEST(StarAnalysisTest, DifferentialNeedsTheAsteroidDistance) {
    StarAnalysisOptions options;
    options.light_deflection = LightDeflectionModel::differential;
    const FixedProvider provider(true);
    const AnalysisEpoch no_asteroid{EPOCH.t, 0.0};
    EXPECT_THROW((void)analyze({full_star(12.0, 1.0), "t"}, options,
                               no_asteroid, provider),
                 std::invalid_argument);
}

TEST(StarAnalysisTest, OccultWithoutTheAsteroidShowsTheStarsOwn) {
    const AnalysisEpoch no_asteroid{EPOCH.t, 0.0};
    EXPECT_EQ(options_at({}, no_asteroid).light_deflection,
              LightDeflectionModel::star);
    EXPECT_EQ(options_at({}, EPOCH).light_deflection,
              LightDeflectionModel::occult);
    EXPECT_NO_THROW((void)analyze({full_star(12.0, 1.0), "t"}, {}, no_asteroid,
                                  FixedProvider(true)));
}

TEST(StarAnalysisTest, WithoutEphemerisThePlaceIsBarycentric) {
    const FixedProvider provider(false);
    const auto star = full_star(12.0, 1.0);
    const auto analysis = analyze({star, "t"}, {}, EPOCH, provider);
    EXPECT_TRUE(analysis.position.corrections.empty());
    EXPECT_DOUBLE_EQ(analysis.position.final_place.ra_deg,
                     star.predict_at(EPOCH.t).ra().to_deg());
}

TEST(StarAnalysisTest, ProjectionAndComparison) {
    StarAnalysisOptions options;
    options.catalog_comparison = true;
    auto star = full_star(12.0, 1.0);
    star.details.size.diameter_mas = 1.0;
    const auto analysis =
        analyze({star, "t"}, options, EPOCH, FixedProvider(true));
    ASSERT_TRUE(analysis.projection);
    EXPECT_NEAR(analysis.projection->diameter_km,
                1.0 / MAS_PER_RAD * 3.0 * AU_M / 1000.0, 1e-9);
    ASSERT_EQ(analysis.comparisons.size(), 1u);
    EXPECT_NEAR(analysis.comparisons[0].d_ra_cosdec_mas, 0.0, 1e-3);
    EXPECT_NEAR(analysis.comparisons[0].sigma_mas, std::hypot(10.0, 10.92), 0.05);
}

TEST(StarAnalysisReportTest, JsonAndXml) {
    const StarAnalysisOptions options;
    const std::vector<StarAnalysis> analyses{
        analyze({full_star(12.0, 1.0), "t"}, options, EPOCH,
                FixedProvider(true))};
    const auto json = nlohmann::json::parse(report_json({analyses, options}));
    EXPECT_EQ(json["stars"][0]["quality"]["verdict"], "good");
    EXPECT_EQ(json["options"]["light_deflection"], "occult");
    EXPECT_EQ(json["stars"][0]["position"]["corrections"].size(), 3u);
    const auto xml = report_xml({analyses, options});
    EXPECT_NE(xml.find("<StarAnalysis>"), std::string::npos);
    EXPECT_NE(xml.find("<verdict>good</verdict>"), std::string::npos);
}

TEST(StarQualityOutputTest, PredictionXmlStaysOccult4s) {
    astrometry::OccultationEvent event;
    event.star_quality = "unreliable";
    event.star_quality_reasons = {"RUWE 2 >= 1.4"};
    const auto xml = io::OccultationXMLIO::write_string({event});
    EXPECT_EQ(xml.find("StarQuality"), std::string::npos);
    EXPECT_EQ(xml.find("unreliable"), std::string::npos);
}

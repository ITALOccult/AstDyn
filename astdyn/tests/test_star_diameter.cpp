/**
 * @file test_star_diameter.cpp
 * @brief Apparent diameter of the star: read from the star CSV and added to
 *        the shadow width as Occult4 does.
 */

#include <gtest/gtest.h>
#include <astdyn/star/StarDiameterEstimate.hpp>
#include <astdyn/astrometry/StarDiameter.hpp>
#include <astdyn/catalog/StarCsvReader.hpp>
#include <astdyn/pipeline/Inputs.hpp>

#include <sstream>

using namespace astdyn;

namespace {

catalog::Star star_from(const std::string& csv) {
    std::istringstream input(csv);
    return catalog::read_gaia_star_csv(input, "star.csv").front();
}

}  // namespace

// OWC prediction 2160-516314-1038014:255296-U179217 (Hristo Pavlov, 14/12/2026):
// star 1.0 mas, asteroid 5.3 km at 4.5166 AU -> Occult4 writes 8.576 km.
TEST(StarDiameter, ShadowWidthAddsTheStarAsOccult4) {
    EXPECT_NEAR(astrometry::shadow_width_km(5.3, 1.0, 4.5166), 8.576, 0.0005);
}

// OWC prediction for (5862): star 1.3 mas, 4.0 km at 1.3082 AU -> 5.233 km.
TEST(StarDiameter, ShadowWidthOfASecondOccult4Event) {
    EXPECT_NEAR(astrometry::shadow_width_km(4.0, 1.3, 1.3082), 5.233, 0.0005);
}

TEST(StarDiameter, UnknownStarDiameterLeavesTheAsteroidDiameter) {
    EXPECT_DOUBLE_EQ(astrometry::shadow_width_km(5.3, 0.0, 4.5166), 5.3);
}

// The Sun (1 R_sun) seen from 1 pc (parallax 1000 mas): 2 R_sun / 1 pc.
TEST(StarDiameter, RadiusAndParallaxGiveTheAngularDiameter) {
    EXPECT_NEAR(astrometry::angular_diameter_from_radius_mas(1.0, 1000.0),
                9.3011, 0.0005);
    EXPECT_DOUBLE_EQ(astrometry::angular_diameter_from_radius_mas(1.0, 0.0), 0.0);
}

TEST(StarCsvReader, ReadsTheStarDiameterColumn) {
    const auto star = star_from("source_id,ra,dec,diameter_mas\n1,10,20,1.0\n");
    EXPECT_DOUBLE_EQ(star.angular_diameter_mas, 1.0);
}

TEST(StarCsvReader, GaiaRadiusAndParallaxGiveTheStarDiameter) {
    const auto star =
        star_from("source_id,ra,dec,parallax,radius_gspphot\n1,10,20,1000,1.0\n");
    EXPECT_NEAR(star.angular_diameter_mas, 9.3011, 0.0005);
}

TEST(StarCsvReader, FlameRadiusWinsOverTheGspPhotRadius) {
    const auto star = star_from(
        "source_id,ra,dec,parallax,radius_gspphot,radius_flame\n1,10,20,1000,2.0,1.0\n");
    EXPECT_NEAR(star.angular_diameter_mas, 9.3011, 0.0005);
}

TEST(StarCsvReader, EmptyFlameRadiusFallsBackOnGspPhot) {
    const auto star = star_from(
        "source_id,ra,dec,parallax,radius_flame,radius_gspphot\n1,10,20,1000,,1.0\n");
    EXPECT_NEAR(star.angular_diameter_mas, 9.3011, 0.0005);
}

TEST(StarCsvReader, ExplicitDiameterWinsOverTheGaiaRadius) {
    const auto star = star_from(
        "source_id,ra,dec,parallax,radius_gspphot,diameter_mas\n1,10,20,1000,1.0,0.4\n");
    EXPECT_DOUBLE_EQ(star.angular_diameter_mas, 0.4);
}

TEST(StarCsvReader, WithoutDiameterColumnsTheStarDiameterIsUnknown) {
    const auto star = star_from("source_id,ra,dec,parallax\n1,10,20,1.0\n");
    EXPECT_DOUBLE_EQ(star.angular_diameter_mas, 0.0);
}

TEST(StarDiameter, SwitchedOffTheStarDiameterIsForgotten) {
    std::vector<catalog::Star> stars{star_from("source_id,ra,dec,diameter_mas\n1,10,20,1.0\n")};
    star::apply_diameter_source(stars, star::DiameterSource::none);
    EXPECT_DOUBLE_EQ(stars.front().angular_diameter_mas, 0.0);
}

TEST(StarDiameter, SourceOptionPicksTheRadius) {
    std::vector<catalog::Star> stars{star_from(
        "source_id,ra,dec,parallax,radius_flame,radius_gspphot,diameter_mas\n"
        "1,10,20,1000,1.0,2.0,0.4\n")};
    star::apply_diameter_source(stars, star::DiameterSource::gspphot);
    EXPECT_NEAR(stars.front().angular_diameter_mas, 18.6022, 0.001);
    star::apply_diameter_source(stars, star::DiameterSource::flame);
    EXPECT_NEAR(stars.front().angular_diameter_mas, 9.3011, 0.0005);
    star::apply_diameter_source(stars, star::DiameterSource::csv);
    EXPECT_DOUBLE_EQ(stars.front().angular_diameter_mas, 0.4);
}

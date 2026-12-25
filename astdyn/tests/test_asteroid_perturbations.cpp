/**
 * @file test_asteroid_perturbations.cpp
 * @brief Tests for asteroid perturbation module
 */

#include <gtest/gtest.h>
#include "astdyn/ephemeris/AsteroidPerturbations.hpp"
#include "astdyn/propagation/Propagator.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/time/epoch.hpp"
#include <algorithm>
#include <iostream>
#include <utility>

using namespace astdyn;
using namespace astdyn::ephemeris;
using namespace astdyn::propagation;

TEST(AsteroidPerturbationsTest, LoadDefault17Set) {
    AsteroidPerturbations ast;
    ast.loadAstDynDefaultSet();
    
    const auto& asteroids = ast.getAsteroids();
    
    // Pluto + the 16 most massive asteroids; number = asteroid number
    EXPECT_EQ(asteroids.size(), 17u);
    
    EXPECT_EQ(asteroids[0].name, "Pluto");
    EXPECT_EQ(asteroids[0].number, 134340);
    EXPECT_EQ(asteroids[0].naif_id, 999);
    
    EXPECT_EQ(asteroids[4].name, "Vesta");
    EXPECT_EQ(asteroids[4].number, 4);
    EXPECT_EQ(asteroids[4].naif_id, 2000004);
}

namespace {
struct ReferencePosition {
    int number;
    double at_epoch_au[3];     // MJD 61200.0 TDB, heliocentric ecliptic J2000
    double one_year_later_au[3];  // MJD 61565.0 TDB
};

// Reference: sb441-n16.bsp (JPL, DE441) rotated to ecliptic J2000 with
// 84381.448"; Pluto (999) from JPL Horizons, centre 500@10. The table is
// two-body from MJD 61200, so the tolerance grows with time.
constexpr ReferencePosition SB441_REFERENCE[] = {
    {134340, {19.657878750, -29.489607082, -2.529623464}, {20.632937428, -29.098181768, -2.854209193}},
    {1, {1.414905384, 2.369595284, -0.185642031}, {-2.045764569, 1.458553910, 0.422927561}},
    {2, {3.050646565, -0.281312709, -0.068885207}, {0.342035620, 1.812218085, -1.285719328}},
    {3, {1.174370848, -2.611929696, 0.544962503}, {1.711978816, 1.044258347, -0.306917501}},
    {4, {2.269028125, -0.544051747, -0.260145220}, {0.637710092, 2.489252137, -0.151534650}},
    {7, {-2.695947314, -0.047855843, -0.255254285}, {-1.150241897, -2.634217285, -0.062811688}},
    {10, {-1.463096519, 2.941220941, -0.050690596}, {-2.920170785, -0.128570718, -0.192003707}},
    {15, {-2.917732497, -0.892729810, -0.631964786}, {-0.593695362, -2.846981447, -0.344367466}},
    {16, {-1.242849429, 2.628005030, -0.089512291}, {-3.282259261, 0.116711828, 0.083619678}},
    {31, {0.133298617, -3.523339605, -1.530284001}, {2.514747337, -1.997456990, -1.484614140}},
    {52, {-0.365725588, 2.723611277, -0.185467622}, {-2.908550718, 0.125218764, 0.288377039}},
    {65, {-3.156419406, -0.553766345, 0.114098490}, {-0.474040105, -2.927875317, 0.177901067}},
    {87, {-1.364426877, 3.404533417, 0.441354196}, {-3.512235862, 1.335285024, 0.715928841}},
    {88, {-3.004877139, -0.111188033, -0.274301203}, {-0.328508912, -2.413668122, -0.054162593}},
    {107, {-1.605723564, 2.803140685, -0.452729331}, {-3.386563613, -0.033903873, 0.086011698}},
    {511, {-2.958030842, 0.237256517, 0.785578349}, {-2.139249658, -2.811609551, 0.825254985}},
    {704, {-2.297471446, -2.420090574, -0.838189867}, {0.760494143, -2.877399950, 0.074965324}},
};

double distance_au(const Eigen::Vector3d& position_au, const double (&reference_au)[3]) {
    return (position_au - Eigen::Vector3d(reference_au[0], reference_au[1], reference_au[2])).norm();
}
}  // namespace

// Regression: the old default table had elements 4-5 AU off (Ceres 4.5 AU).
TEST(AsteroidPerturbationsTest, DefaultSetPositionsMatchJplEphemeris) {
    AsteroidPerturbations ast;
    ast.loadAstDynDefaultSet();
    constexpr double AU_M = constants::AU * 1000.0;
    for (const auto& reference : SB441_REFERENCE) {
        const auto& all = ast.getAsteroids();
        const auto it = std::find_if(all.begin(), all.end(),
                                     [&](const AsteroidData& a) { return a.number == reference.number; });
        ASSERT_NE(it, all.end()) << reference.number;
        const Eigen::Vector3d at_epoch = ast.getPosition(*it, time::EpochTDB::from_mjd(61200.0)).to_eigen_si() / AU_M;
        const Eigen::Vector3d one_year = ast.getPosition(*it, time::EpochTDB::from_mjd(61565.0)).to_eigen_si() / AU_M;
        // Pluto: Horizons 999 is the body, the elements are AstDyS (134340).
        const double epoch_tolerance_au = reference.number == 134340 ? 1.0e-4 : 1.0e-5;
        EXPECT_LT(distance_au(at_epoch, reference.at_epoch_au), epoch_tolerance_au) << it->name;
        EXPECT_LT(distance_au(one_year, reference.one_year_later_au), 1.0e-2) << it->name;
    }
}

TEST(AsteroidPerturbationsTest, DefaultSetUsesDe441Masses) {
    AsteroidPerturbations ast;
    ast.loadAstDynDefaultSet();
    // JPL IOM 392R-21-005 Table 1 (DE441), km^3/s^2.
    const std::pair<int, double> expected_gm[] = {{1, 62.628889}, {4, 17.288233}, {2, 13.665878},
                                                  {10, 5.625148}, {511, 3.894483}, {65, 0.938106}};
    for (const auto& [number, gm_km3_s2] : expected_gm) {
        const auto& all = ast.getAsteroids();
        const auto it = std::find_if(all.begin(), all.end(),
                                     [&](const AsteroidData& a) { return a.number == number; });
        ASSERT_NE(it, all.end());
        EXPECT_NEAR(it->gm.to_km3_s2(), gm_km3_s2, 1.0e-6) << it->name;
    }
}

TEST(AsteroidPerturbationsTest, LoadDefault30Set) {
    AsteroidPerturbations ast;
    ast.loadDefault30Asteroids();
    
    const auto& asteroids = ast.getAsteroids();
    EXPECT_EQ(asteroids.size(), 30);
    
    // Check some members
    EXPECT_EQ(asteroids[0].name, "Ceres");
    EXPECT_EQ(asteroids[3].name, "Vesta");
}

TEST(AsteroidPerturbationsTest, PropagatorSettingsDefaults) {
    PropagatorSettings settings;
    
    // Check new high-precision defaults
    EXPECT_TRUE(settings.include_asteroids);
    EXPECT_TRUE(settings.use_default_asteroid_set);
    EXPECT_FALSE(settings.use_default_30_set);
    EXPECT_TRUE(settings.include_sun_j2);
    EXPECT_TRUE(settings.include_earth_j2);

    // No default SPK path, and that is correct: with use_default_asteroid_set
    // ForceField calls loadAstDynDefaultSet(), which carries the seventeen
    // massive perturbers as hardcoded Keplerian elements. The SPK file is an
    // optional refinement, not the primary channel, so an empty path means
    // "use the built-in set", not "no asteroids".
    EXPECT_TRUE(settings.asteroid_ephemeris_file.empty());
}

TEST(AsteroidPerturbationsTest, AccelerationCalculation) {
    AsteroidPerturbations ast;
    ast.loadAstDynDefaultSet();
    
    // Test object at 2 AU
    Eigen::Vector3d pos_au(2.0, 0.0, 0.0);
    double mjd = 60000.0;
    Eigen::Vector3d sun_pos_bary_au(0.0, 0.0, 0.0);
    
    // Compute perturbation (analytical fallback since no SPK loaded here)
    Eigen::Vector3d acc = ast.computePerturbationRaw(
        pos_au, mjd, sun_pos_bary_au,
        astdyn::ephemeris::PerturbationFrame::ECLIPTIC);

    // Acceleration should be non-zero
    EXPECT_GT(acc.norm(), 0.0);
    
    // Should be very small compared to Sun gravity (~mu/r^2 = 3e-4 / 4 = 7e-5)
    // Massive asteroids produce around 1e-12 to 1e-10 AU/d^2
    EXPECT_LT(acc.norm(), 1e-8);
}

int main(int argc, char **argv) {
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}

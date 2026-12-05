/**
 * @file test_perturber_selection.cpp
 * @brief Selection of the asteroid perturbers from the DE441 list.
 */

#include <gtest/gtest.h>
#include <astdyn/ephemeris/AsteroidPerturbations.hpp>
#include <astdyn/ephemeris/De441Perturbers.hpp>
#include <astdyn/propagation/ForceField.hpp>
#include <algorithm>
#include <set>

using namespace astdyn;
using astdyn::ephemeris::AsteroidPerturbations;

namespace {
std::set<int> naif_ids(const AsteroidPerturbations& perturbers) {
    std::set<int> ids;
    for (const auto& a : perturbers.getAsteroids()) ids.insert(a.naif_id);
    return ids;
}

propagation::PropagatorSettings asteroids_only() {
    propagation::PropagatorSettings settings;
    settings.include_planets = false;
    settings.include_moon = false;
    settings.include_relativity = false;
    settings.include_earth_j2 = false;
    settings.include_sun_j2 = false;
    settings.include_asteroids = true;
    return settings;
}
}  // namespace

TEST(PerturberSelectionTest, De441ListHas373BodiesAndStartsWithSb441N16) {
    EXPECT_EQ(ephemeris::de441::PERTURBER_COUNT, 373);
    EXPECT_EQ(ephemeris::de441::PERTURBERS[0].number, 1);
    EXPECT_NEAR(ephemeris::de441::PERTURBERS[0].gm_km3_s2, 62.62888864, 1e-6);
}

TEST(PerturberSelectionTest, SixteenMostMassiveIsTheDefaultSet) {
    AsteroidPerturbations default_set;
    default_set.loadAstDynDefaultSet();
    AsteroidPerturbations selection;
    selection.loadSelection(16, {});
    EXPECT_EQ(naif_ids(selection), naif_ids(default_set));
    for (const auto& a : selection.getAsteroids()) EXPECT_TRUE(a.has_analytic_elements) << a.name;
}

TEST(PerturberSelectionTest, ExplicitListKeepsOrderAndIgnoresUnknownNumbers) {
    AsteroidPerturbations selection;
    selection.loadSelection(0, {4, 1, 99999999});
    const auto& bodies = selection.getAsteroids();
    ASSERT_EQ(bodies.size(), 3u);  // Pluto + Vesta + Ceres
    EXPECT_EQ(bodies[0].number, 134340);
    EXPECT_EQ(bodies[1].number, 4);
    EXPECT_EQ(bodies[2].number, 1);
}

TEST(PerturberSelectionTest, BodiesWithoutSpkAndElementsAreDropped) {
    AsteroidPerturbations selection;
    selection.loadSelection(50, {});
    EXPECT_EQ(selection.getAsteroids().size(), 51u);  // Pluto + 50
    // No SPK loaded: only the 16 with elements (and Pluto) can be placed.
    EXPECT_EQ(selection.dropBodiesWithoutPositions(), 34);
    EXPECT_EQ(selection.getAsteroids().size(), 17u);
}

TEST(PerturberSelectionTest, ForceFieldExcludesTheTarget) {
    auto settings = asteroids_only();
    settings.exclude_asteroids_list = {1};
    const propagation::ForceField field(settings);
    ASSERT_NE(field.asteroid_perturbations(), nullptr);
    EXPECT_FALSE(field.asteroid_perturbations()->isAsteroidEnabled(1));
    EXPECT_TRUE(field.asteroid_perturbations()->isAsteroidEnabled(4));
}

TEST(PerturberSelectionTest, ForceFieldUsesTheExplicitList) {
    auto settings = asteroids_only();
    settings.use_default_asteroid_set = false;
    settings.include_asteroids_list = {1, 2};
    const propagation::ForceField field(settings);
    ASSERT_NE(field.asteroid_perturbations(), nullptr);
    EXPECT_EQ(field.asteroid_perturbations()->getAsteroids().size(), 3u);  // Pluto, Ceres, Pallas
}

TEST(PerturberSelectionTest, MissingSpkFileIsReported) {
    auto settings = asteroids_only();
    settings.asteroid_count = 16;
    settings.asteroid_ephemeris_file = "/nonexistent/sb441-n373s.bsp";
    EXPECT_THROW(propagation::ForceField field(settings), std::runtime_error);
}

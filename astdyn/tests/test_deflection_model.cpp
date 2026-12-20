/**
 * @file test_deflection_model.cpp
 * @brief Light deflection of a source at a finite distance (an asteroid) and
 * the models of star.light_deflection.
 *
 * Reference values: erfa.ld (pyERFA 2.0.1.5) with q the Sun-to-source
 * direction, observer at the origin, Sun at +x 1 AU away, source at
 * elongation psi and r AU from the observer. Script:
 * ~/claude/deflection-study/erfa_finite_reference.py.
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/AstrometricCorrections.hpp>
#include <astdyn/astrometry/OccultationLogic.hpp>

#include "../src/astrometry/OccultationStarPlace.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <stdexcept>

using astdyn::astrometry::deflected_finite_source;
using astdyn::astrometry::LightDeflectionModel;
using astdyn::astrometry::light_deflection_model_named;
using astdyn::astrometry::occultation::DeflectionGeometry;
using astdyn::astrometry::occultation::deflected_star_direction;

namespace {
constexpr double AU_M = 149597870700.0;
constexpr double MAS_PER_RAD = 180.0 / M_PI * 3600.0 * 1000.0;

struct ErfaFinite {
    double elongation_deg;
    double distance_au;
    double asteroid_mas;
    double star_mas;
};

constexpr ErfaFinite ERFA_LD[] = {
    {90.0, 2.0, 2.516589, 4.071927},
    {40.0, 3.5, 8.126017, 11.187526},
    {150.0, 1.2, 0.586606, 1.091069},
    {20.0, 1.0, 3.416752, 23.093044},
};

const Eigen::Vector3d SUN_M(AU_M, 0.0, 0.0);

Eigen::Vector3d direction_at_elongation(double elongation_deg) {
    const double psi_rad = elongation_deg * M_PI / 180.0;
    return {std::cos(psi_rad), std::sin(psi_rad), 0.0};
}

double angle_mas(const Eigen::Vector3d& a, const Eigen::Vector3d& b) {
    return std::atan2(a.cross(b).norm(), a.dot(b)) * MAS_PER_RAD;
}

double model_shift_mas(const ErfaFinite& ref, LightDeflectionModel model) {
    const Eigen::Vector3d u = direction_at_elongation(ref.elongation_deg);
    const DeflectionGeometry geometry{u, SUN_M, ref.distance_au * AU_M};
    return angle_mas(u, deflected_star_direction(geometry, model));
}
}  // namespace

TEST(FiniteSourceDeflectionTest, MatchesErfa) {
    for (const auto& ref : ERFA_LD) {
        const Eigen::Vector3d u = direction_at_elongation(ref.elongation_deg);
        const double got_mas =
            angle_mas(u, deflected_finite_source(u * ref.distance_au * AU_M, SUN_M));
        EXPECT_NEAR(got_mas, ref.asteroid_mas, 1.0e-4 * ref.asteroid_mas)
            << "elongation " << ref.elongation_deg << " deg";
    }
}

TEST(FiniteSourceDeflectionTest, FarSourceIsDeflectedAsAStar) {
    const Eigen::Vector3d u = direction_at_elongation(40.0);
    const double far_mas = angle_mas(u, deflected_finite_source(u * 1.0e9 * AU_M, SUN_M));
    EXPECT_NEAR(far_mas, 11.187526, 1.0e-3);
}

TEST(FiniteSourceDeflectionTest, BendsAwayFromTheSunLessThanAStar) {
    for (const auto& ref : ERFA_LD) {
        const Eigen::Vector3d u = direction_at_elongation(ref.elongation_deg);
        const Eigen::Vector3d shift =
            deflected_finite_source(u * ref.distance_au * AU_M, SUN_M) - u;
        const Eigen::Vector3d towards_sun = Eigen::Vector3d::UnitX() - u.x() * u;
        EXPECT_LT(shift.dot(towards_sun), 0.0);
        EXPECT_LT(ref.asteroid_mas, ref.star_mas);
    }
}

TEST(LightDeflectionModelTest, StarModelBendsTheWholeStarDeflection) {
    for (const auto& ref : ERFA_LD)
        EXPECT_NEAR(model_shift_mas(ref, LightDeflectionModel::star), ref.star_mas,
                    1.0e-4 * ref.star_mas);
}

TEST(LightDeflectionModelTest, DifferentialModelLeavesStarMinusAsteroid) {
    for (const auto& ref : ERFA_LD) {
        const double expected_mas = ref.star_mas - ref.asteroid_mas;
        EXPECT_NEAR(model_shift_mas(ref, LightDeflectionModel::differential),
                    expected_mas, 1.0e-4 * ref.star_mas)
            << "elongation " << ref.elongation_deg << " deg";
    }
}

TEST(LightDeflectionModelTest, NoneLeavesTheStar) {
    EXPECT_EQ(model_shift_mas(ERFA_LD[1], LightDeflectionModel::none), 0.0);
}

TEST(LightDeflectionModelTest, NamesOfTheConfigurationKey) {
    EXPECT_EQ(light_deflection_model_named("none"), LightDeflectionModel::none);
    EXPECT_EQ(light_deflection_model_named("star"), LightDeflectionModel::star);
    EXPECT_EQ(light_deflection_model_named("differential"),
              LightDeflectionModel::differential);
    EXPECT_EQ(light_deflection_model_named("owc"), LightDeflectionModel::owc);
    EXPECT_THROW((void)light_deflection_model_named("diferential"),
                 std::invalid_argument);
}

TEST(LightDeflectionModelTest, DefaultIsTheStarAsBefore) {
    EXPECT_EQ(astdyn::astrometry::OccultationConfig{}
                  .star_options.light_deflection,
              LightDeflectionModel::star);
}

TEST(LightDeflectionModelTest, OwcModelBendsByOccultWatchersShare) {
    const auto& ref = ERFA_LD[1];
    const Eigen::Vector3d u = direction_at_elongation(ref.elongation_deg);
    const DeflectionGeometry bright{u, SUN_M, ref.distance_au * AU_M, 9.0};
    const DeflectionGeometry faint{u, SUN_M, ref.distance_au * AU_M, 14.0};
    EXPECT_NEAR(angle_mas(u, deflected_star_direction(
                                 bright, LightDeflectionModel::owc)),
                0.47 * ref.star_mas, 1.0e-4 * ref.star_mas);
    EXPECT_NEAR(angle_mas(u, deflected_star_direction(
                                 faint, LightDeflectionModel::owc)),
                0.25 * ref.star_mas, 1.0e-4 * ref.star_mas);
}

TEST(LightDeflectionModelTest, OccultBendsTheStarAsDifferentialAndNotTheAsteroid) {
    EXPECT_EQ(light_deflection_model_named("occult"), LightDeflectionModel::occult);
    for (const auto& ref : ERFA_LD)
        EXPECT_DOUBLE_EQ(model_shift_mas(ref, LightDeflectionModel::occult),
                         model_shift_mas(ref, LightDeflectionModel::differential));
    EXPECT_FALSE(astdyn::star::is_asteroid_place_deflected(LightDeflectionModel::occult));
    for (auto m : {LightDeflectionModel::none, LightDeflectionModel::star,
                   LightDeflectionModel::differential, LightDeflectionModel::owc})
        EXPECT_TRUE(astdyn::star::is_asteroid_place_deflected(m));
}

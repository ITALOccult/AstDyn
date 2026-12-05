/**
 * @file test_light_deflection.cpp
 * @brief Validation of the solar gravitational light deflection.
 *
 * Regression test for a unit bug: SCHWARZSCHILD_SUN is in km while the
 * observer->Sun vector is in metres, which made the deflection 1000 times too
 * small. Reference value: the deflection of a ray at 90 deg from the Sun,
 * seen from 1 AU, is  2GM/(c^2 d) = 4.07 mas.
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/AstrometricCorrections.hpp>
#include <astdyn/core/Constants.hpp>
#include <Eigen/Dense>
#include <cmath>

using astdyn::astrometry::deflessione_relativistica;
using namespace astdyn::constants;

namespace {
constexpr double AU_M = 149597870700.0;
constexpr double MAS_PER_RAD = 180.0 / M_PI * 3600.0 * 1000.0;  // 2.0626e8

double deflection_mas(const Eigen::Vector3d& u, const Eigen::Vector3d& sun_m) {
    const Eigen::Vector3d out = deflessione_relativistica(u * 1.0e15, sun_m).normalized();
    // atan2 of |u x out| and u.out: acos() loses all precision for angles of
    // ~1e-8 rad (cos = 1 - 1e-16).
    return std::atan2(u.cross(out).norm(), u.dot(out)) * MAS_PER_RAD;
}
}  // namespace

TEST(LightDeflectionTest, NinetyDegreesFromSunAtOneAU) {
    const Eigen::Vector3d sun(AU_M, 0.0, 0.0);
    const Eigen::Vector3d u(0.0, 1.0, 0.0);
    const double expected = 2.0 * GM_SUN * 1.0e9 / (C_LIGHT * C_LIGHT * 1.0e6) / AU_M * MAS_PER_RAD;
    EXPECT_NEAR(expected, 4.07, 0.01);
    EXPECT_NEAR(deflection_mas(u, sun), expected, 1.0e-3);
}

TEST(LightDeflectionTest, VanishesOppositeToSun) {
    const Eigen::Vector3d sun(AU_M, 0.0, 0.0);
    const Eigen::Vector3d u(-1.0, 0.0, 0.0);
    EXPECT_LT(deflection_mas(u, sun), 1.0e-6);
}

TEST(LightDeflectionTest, ScalesWithInverseDistance) {
    const Eigen::Vector3d u(0.0, 1.0, 0.0);
    const double d1 = deflection_mas(u, Eigen::Vector3d(AU_M, 0.0, 0.0));
    const double d2 = deflection_mas(u, Eigen::Vector3d(2.0 * AU_M, 0.0, 0.0));
    EXPECT_NEAR(d1 / d2, 2.0, 1.0e-3);
}

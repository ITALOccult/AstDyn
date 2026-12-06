/**
 * @file test_light_deflection.cpp
 * @brief Validation of the solar gravitational light deflection against ERFA.
 *
 * Two past bugs are covered:
 *  - units: SCHWARZSCHILD_SUN is in km while the observer->Sun vector is in
 *    metres, which made the deflection 1000 times too small;
 *  - form: the old expression bent the ray TOWARDS the Sun with magnitude
 *    ~ sin(psi)(1+cos psi) instead of AWAY from it with ~ cot(psi/2). The two
 *    coincide in magnitude only at psi = 90 deg, so a 90-deg test alone
 *    cannot catch it.
 *
 * Reference values: erfa.ldsun (pyERFA 2.x) for a source at infinity seen by
 * an observer at 1 AU from the Sun, elongation psi from the Sun, written here
 * so that the test does not need Python at run time.
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/AstrometricCorrections.hpp>
#include <Eigen/Dense>
#include <cmath>

using astdyn::astrometry::deflessione_relativistica;

namespace {
constexpr double AU_M = 149597870700.0;
constexpr double MAS_PER_RAD = 180.0 / M_PI * 3600.0 * 1000.0;

struct ErfaReference {
    double elongation_deg;
    double deflection_mas;
};

// erfa.ldsun(p, e=[-1,0,0], em=1.0): angle between input and output direction.
constexpr ErfaReference ERFA_LDSUN[] = {
    {90.0, 4.071927}, {10.0, 46.542334}, {1.0, 466.596577},
    {150.0, 1.091069}, {170.0, 0.356247}, {179.0, 0.035535},
};

Eigen::Vector3d direction_at_elongation(double elongation_deg) {
    const double psi_rad = elongation_deg * M_PI / 180.0;
    return {std::cos(psi_rad), std::sin(psi_rad), 0.0};
}

// Observer at the origin, Sun at +x, 1 AU away.
Eigen::Vector3d deflected(const Eigen::Vector3d& u, double sun_dist_m = AU_M) {
    const Eigen::Vector3d sun_m(sun_dist_m, 0.0, 0.0);
    return deflessione_relativistica(u * 1.0e15, sun_m).normalized();
}

// atan2 of |u x out| and u.out: acos() loses all precision at ~1e-8 rad.
double angle_mas(const Eigen::Vector3d& a, const Eigen::Vector3d& b) {
    return std::atan2(a.cross(b).norm(), a.dot(b)) * MAS_PER_RAD;
}
}  // namespace

TEST(LightDeflectionTest, MatchesErfaAtSeveralElongations) {
    for (const auto& ref : ERFA_LDSUN) {
        const Eigen::Vector3d u = direction_at_elongation(ref.elongation_deg);
        const double got_mas = angle_mas(u, deflected(u));
        // 1e-4 relative: AstDyn's GM_sun and ERFA's SRS differ by ~1e-8.
        EXPECT_NEAR(got_mas, ref.deflection_mas, 1.0e-4 * ref.deflection_mas + 1.0e-6)
            << "elongation " << ref.elongation_deg << " deg";
    }
}

TEST(LightDeflectionTest, BendsAwayFromTheSun) {
    for (const auto& ref : ERFA_LDSUN) {
        const Eigen::Vector3d u = direction_at_elongation(ref.elongation_deg);
        const Eigen::Vector3d shift = deflected(u) - u;
        // The Sun is along +x: moving away from it means a negative x shift
        // relative to the component of +x perpendicular to u.
        const Eigen::Vector3d towards_sun = Eigen::Vector3d::UnitX() - u.dot(Eigen::Vector3d::UnitX()) * u;
        EXPECT_LT(shift.dot(towards_sun), 0.0) << "elongation " << ref.elongation_deg << " deg";
    }
}

TEST(LightDeflectionTest, VanishesOppositeToSun) {
    const Eigen::Vector3d u(-1.0, 0.0, 0.0);
    EXPECT_LT(angle_mas(u, deflected(u)), 1.0e-6);
}

TEST(LightDeflectionTest, ScalesWithInverseDistance) {
    const Eigen::Vector3d u = direction_at_elongation(90.0);
    const double d1 = angle_mas(u, deflected(u, AU_M));
    const double d2 = angle_mas(u, deflected(u, 2.0 * AU_M));
    EXPECT_NEAR(d1 / d2, 2.0, 1.0e-3);
}

TEST(LightDeflectionTest, PreservesTheVectorLength) {
    const Eigen::Vector3d rho = direction_at_elongation(10.0) * 3.0e11;
    const Eigen::Vector3d out = deflessione_relativistica(rho, Eigen::Vector3d(AU_M, 0.0, 0.0));
    EXPECT_NEAR(out.norm(), rho.norm(), 1.0e-6 * rho.norm());
}

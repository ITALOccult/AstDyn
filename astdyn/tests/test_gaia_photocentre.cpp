/**
 * @file test_gaia_photocentre.cpp
 * @brief Photocentre of the computed Gaia positions
 *        (diffcorr.gaia_photocentre): size, direction and sign on known
 *        geometry, and the brightness integral the factor comes from.
 */
#include <gtest/gtest.h>

#include <astdyn/astrometry/Photocentre.hpp>
#include <cmath>

using namespace astdyn;
using astrometry::photocentre_offset_m;

namespace {

constexpr double AU_M = 149597870700.0;
constexpr double DEG = M_PI / 180.0;
constexpr double RADIUS_M = 50000.0;

/// Centre of light, in radii towards the Sun, of a Lommel-Seeliger sphere
/// seen along z: brightness mu0 / (mu0 + mu) summed over the disc.
double integrated_offset(double phase_rad) {
    constexpr int CELLS = 1000;
    double light = 0.0;
    double moment = 0.0;
    for (int i = 0; i < CELLS * CELLS; ++i) {
        const double x = (2.0 * (i % CELLS) + 1.0) / CELLS - 1.0;
        const double y = (2.0 * (i / CELLS) + 1.0) / CELLS - 1.0;
        const double z_squared = 1.0 - x * x - y * y;
        if (z_squared <= 0.0) continue;
        const double mu = std::sqrt(z_squared);
        const double mu0 = mu * std::cos(phase_rad) + x * std::sin(phase_rad);
        if (mu0 <= 0.0) continue;
        light += mu0 / (mu0 + mu);
        moment += x * mu0 / (mu0 + mu);
    }
    return moment / light;
}

}  // namespace

TEST(GaiaPhotocentre, FactorIsTheLommelSeeligerIntegral) {
    for (const double phase_deg : {2.0, 10.0, 20.0}) {
        const double phase_rad = phase_deg * DEG;
        const double exact = integrated_offset(phase_rad);
        const double model = astrometry::LOMMEL_SEELIGER_OFFSET *
                             std::sin(phase_rad / 2.0);
        EXPECT_NEAR(model / exact, 1.0, 0.04) << phase_deg << " deg";
    }
}

// Observer at the origin, Sun at 1 au on +x, asteroid at 2 au on +y:
// phase = atan(1/2), and the Sun is on the +x side of the asteroid.
TEST(GaiaPhotocentre, PointsToTheSunByTheHalfPhaseSine) {
    const Eigen::Vector3d asteroid(0.0, 2.0 * AU_M, 0.0);
    const Eigen::Vector3d sun(AU_M, 0.0, 0.0);
    const Eigen::Vector3d offset =
        photocentre_offset_m(asteroid, sun, RADIUS_M);
    const double expected_m =
        2.0 / 3.0 * RADIUS_M * std::sin(0.5 * std::atan(0.5));
    EXPECT_NEAR(offset.x(), expected_m, 1e-6 * expected_m);
    EXPECT_NEAR(offset.y(), 0.0, 1e-6);
    EXPECT_NEAR(offset.z(), 0.0, 1e-6);
}

TEST(GaiaPhotocentre, VanishesAtOppositionAndWithoutARadius) {
    const Eigen::Vector3d asteroid(-2.0 * AU_M, 0.0, 0.0);
    const Eigen::Vector3d sun(AU_M, 0.0, 0.0);
    EXPECT_EQ(photocentre_offset_m(asteroid, sun, RADIUS_M).norm(), 0.0);
    const Eigen::Vector3d aside(0.0, 2.0 * AU_M, 0.0);
    EXPECT_EQ(photocentre_offset_m(aside, sun, 0.0).norm(), 0.0);
}

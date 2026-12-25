/**
 * @file test_residual_deflection.cpp
 * @brief Solar light deflection of ResidualCalculator (optional, off by
 *        default) against the analytic 2GM/(c^2 d) cot(psi/2).
 *
 * v3.1.1 bent the ray by tan(psi/2) instead of cot(psi/2) (the old form
 * already fixed in astrometry::deflessione_relativistica) and kept the
 * correction in an Eigen expression that referred to a destroyed temporary:
 * with the v3.1.1 build the computed place jumped to RA 90 deg, Dec 0.
 */

#include <gtest/gtest.h>

#include <astdyn/core/physics_types.hpp>
#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/orbit_determination/Residuals.hpp>
#include <astdyn/propagation/OrbitalElements.hpp>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>

using namespace astdyn;

namespace {

const char* ephemeris_path() { return std::getenv("ASTDYN_EPHEMERIS_PATH"); }

Eigen::Vector3d unit_vector(double ra_rad, double dec_rad) {
    return {std::cos(dec_rad) * std::cos(ra_rad),
            std::cos(dec_rad) * std::sin(ra_rad), std::sin(dec_rad)};
}

Eigen::Vector3d computed_direction(
    orbit_determination::ResidualCalculator<core::ECLIPJ2000>& calculator,
    const observations::OpticalObservation& obs,
    const physics::CartesianStateTyped<core::ECLIPJ2000>& state) {
    const auto residual = calculator.compute_residual(obs, state);
    return unit_vector(residual->computed_ra.to_rad(),
                       residual->computed_dec.to_rad());
}

}  // namespace

TEST(ResidualDeflection, BendsByTheSchwarzschildCotangentLaw) {
    const char* path = ephemeris_path();
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    // (820987) 2015 BK290, AstDyS elements at MJD 61200 TDT.
    const auto state = propagation::keplerian_to_cartesian<core::ECLIPJ2000>(
        physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            time::EpochTDB::from_mjd(61200.0),
            {2.68777076554469, 0.103208119159221, 11.8524777541786,
             253.159103985645, 98.1398343280325, 333.016364934386}));
    const auto observations = observations::RWOReader::readFile(
        std::string(ASTDYN_TEST_DATA_DIR) + "/820987.rwo");
    ASSERT_FALSE(observations.empty());
    const auto& obs = observations.back();

    orbit_determination::ResidualCalculator<core::ECLIPJ2000> calculator(
        ephemeris);
    const Eigen::Vector3d straight =
        computed_direction(calculator, obs, state);
    calculator.set_light_deflection(astdyn::core::Switch::On);
    const Eigen::Vector3d bent = computed_direction(calculator, obs, state);

    const Eigen::Vector3d to_sun =
        -calculator.get_observer_position(obs)->to_eigen_si();
    const double psi = std::acos(to_sun.normalized().dot(straight));
    const double schwarzschild_m =
        2.0 * physics::GravitationalParameter::sun().to_m3_s2() /
        std::pow(physics::SpeedOfLight::to_ms(), 2);
    const double expected_rad =
        schwarzschild_m / to_sun.norm() / std::tan(psi / 2.0);
    const double shift_rad = std::asin(straight.cross(bent).norm());
    EXPECT_NEAR(shift_rad, expected_rad, 0.02 * expected_rad)
        << "elongation " << psi * 180.0 / M_PI << " deg";
    // Away from the Sun: the bent ray points less towards it.
    EXPECT_LT(bent.dot(to_sun.normalized()), straight.dot(to_sun.normalized()));
}

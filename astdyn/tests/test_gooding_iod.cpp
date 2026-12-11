/**
 * @file test_gooding_iod.cpp
 * @brief GoodingIOD on real observations of (203) Pompeja.
 *
 * v3.1.1 converted metres to AU with constants::AU, which is in km: the
 * observer and object vectors came out 1000 times too large, the slant
 * ranges were lost and the "solution" sat at the Earth (r = 0.98 AU,
 * a = 0.49 AU) whatever the starting ranges. It also reported the
 * starting ranges instead of the converged ones.
 */

#include <gtest/gtest.h>

#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/observations/ObservatoryDatabase.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <astdyn/orbit_determination/GoodingIOD.hpp>
#include <cstdlib>
#include <fstream>
#include <memory>

using namespace astdyn;

namespace {

constexpr double AU_M = 1.495978707e11;
constexpr double GM_SUN_M3_S2 = 1.32712440018e20;

double semi_major_axis_au(const Eigen::Matrix<double, 6, 1>& state_si) {
    const double r_m = state_si.head<3>().norm();
    const double v2 = state_si.tail<3>().squaredNorm();
    return 1.0 / (2.0 / r_m - v2 / GM_SUN_M3_S2) / AU_M;
}

}  // namespace

// AstDyS orbit of (203) Pompeja: a = 2.7385 AU. Three observations of the
// recent fixture, 2 and 4 nights apart. The solution has ranges of about
// 2.40 and 2.44 AU. Starts far from it (2 or 3 AU) make the Newton
// iteration wander for 50-80 steps along a path that rounding differences
// between platforms change: it converged on Linux and macOS and not on
// Windows (MinGW). Starts within ~0.2 AU converge in 12-20 steps.
TEST(GoodingIod, PompejaOrbitIsPhysical) {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    // Without the observatory positions (geocentric observer) the result
    // misses the bounds below: the 4-day arc is short.
    const char* codes = std::getenv("ASTDYN_OBSCODES");
    if (!codes || !std::ifstream(codes).good())
        GTEST_SKIP() << "ASTDYN_OBSCODES not set";
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(codes);
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    const auto all = observations::RWOReader::readFile(
        std::string(ASTDYN_TEST_DATA_DIR) + "/pompeja_203_recent100.rwo");
    ASSERT_GT(all.size(), 10u);

    orbit_determination::GoodingIOD iod(ephemeris);
    const auto guess = physics::Distance::from_au(2.3);
    const auto result = iod.compute(all[0], all[6], all[10], {guess, guess});

    ASSERT_TRUE(result.success) << result.error_message;
    ASSERT_EQ(result.solutions.size(), 1u);
    const auto& solution = result.solutions[0];
    const auto state = solution.state.to_eigen_si();
    EXPECT_GT(state.head<3>().norm() / AU_M, 2.3);
    EXPECT_NEAR(semi_major_axis_au(state), 2.7385, 0.3);
    EXPECT_NEAR(solution.rho1.to_au(), solution.rho3.to_au(), 0.2);

    // Another start converges to the same ranges, not to the guess; the
    // 1e-7 rad tolerance on a 4-day arc fixes them to ~5e-3 AU.
    const auto other = iod.compute(
        all[0], all[6], all[10],
        {physics::Distance::from_au(2.6), physics::Distance::from_au(2.6)});
    ASSERT_TRUE(other.success) << other.error_message;
    const auto& again = other.solutions[0];
    EXPECT_NEAR(again.rho1.to_au(), solution.rho1.to_au(), 0.01);
    EXPECT_NEAR(again.rho2.to_au(), solution.rho2.to_au(), 0.01);
    EXPECT_NEAR(again.rho3.to_au(), solution.rho3.to_au(), 0.01);
    EXPECT_GT(std::abs(again.rho1.to_au() - 2.6), 0.1);
}


// Starts at 2 and 3 AU wander for 50-80 Newton steps (see above). With the
// iterations capped at 30 the wandering path never converges: the solver
// must restart from its fixed ladder of equal ranges and land on the same
// solution as a near start. Before 4.2.1 it failed.
TEST(GoodingIod, FarStartsFallBackToTheSameSolution) {
    const char* path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!path || !std::ifstream(path).good())
        GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const char* codes = std::getenv("ASTDYN_OBSCODES");
    if (!codes || !std::ifstream(codes).good())
        GTEST_SKIP() << "ASTDYN_OBSCODES not set";
    observations::ObservatoryDatabase::getInstance().loadFromMPCFile(codes);
    auto ephemeris = std::make_shared<ephemeris::PlanetaryEphemeris>(
        std::make_shared<ephemeris::DE441Provider>(path));
    const auto all = observations::RWOReader::readFile(
        std::string(ASTDYN_TEST_DATA_DIR) + "/pompeja_203_recent100.rwo");
    ASSERT_GT(all.size(), 10u);

    orbit_determination::GoodingIOD::Settings settings;
    settings.max_iterations = 30;
    orbit_determination::GoodingIOD iod(ephemeris, settings);
    const auto near = physics::Distance::from_au(2.3);
    const auto reference =
        iod.compute(all[0], all[6], all[10], {near, near});
    ASSERT_TRUE(reference.success) << reference.error_message;
    for (double start_au : {2.0, 3.0}) {
        const auto start = physics::Distance::from_au(start_au);
        const auto result =
            iod.compute(all[0], all[6], all[10], {start, start});
        ASSERT_TRUE(result.success) << start_au << " AU";
        EXPECT_NEAR(result.solutions[0].rho1.to_au(),
                    reference.solutions[0].rho1.to_au(), 0.01);
        EXPECT_NEAR(result.solutions[0].rho3.to_au(),
                    reference.solutions[0].rho3.to_au(), 0.01);
    }
}

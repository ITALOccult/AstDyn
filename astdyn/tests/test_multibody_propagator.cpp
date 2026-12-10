/**
 * @file test_multibody_propagator.cpp
 * @brief Characterization of MultiBodyPropagator and
 *        RelativeMultiBodyPropagator (Haumea system, 2 to 5.5 days).
 *
 * Written on 2026-12-10 before refactoring the propagator for the Gold
 * certification. Up to v3.1.1 Dynamics::operator() kept the heliocentric
 * perturber positions in `auto` variables holding Eigen expressions over a
 * temporary (stack-use-after-scope, found by ASan): results depended on the
 * build and differed by up to ~1.9 km here. The reference states below come
 * from the corrected code; RelativeMultiBodyPropagator was already correct
 * and its references come from v3.1.1 (GCC 13, -O3, -ffp-contract=off, DE440s); the
 * tolerance (1 m, 1 micrometre/s) covers compiler differences, not the bug.
 */

#include <gtest/gtest.h>
#include <astdyn/AstDynEngine.hpp>
#include <astdyn/propagation/Integrator.hpp>
#include <astdyn/propagation/MultiBodyPropagator.hpp>
#include <astdyn/propagation/RelativeMultiBodyPropagator.hpp>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

using namespace astdyn;
using namespace astdyn::propagation;

namespace {

using Position = math::Vector3<core::ECLIPJ2000, physics::Distance>;
using Velocity = math::Vector3<core::ECLIPJ2000, physics::Velocity>;

const char* ephemeris_path() { return std::getenv("ASTDYN_EPHEMERIS_PATH"); }
bool is_readable(const char* path) { return path && std::ifstream(path).good(); }

struct Expected { const char* name; double state[6]; };

MultiBodyState body(const char* name, double gm_km3_s2, Position p, Velocity v) {
    MultiBodyState s;
    s.name = name;
    s.gm = physics::GravitationalParameter::from_km3_s2(gm_km3_s2);
    s.position = p;
    s.velocity = v;
    return s;
}

std::vector<MultiBodyState> haumea_system() {
    const Position hp = Position::from_si(-5.513013154703953e+12, -3.563873466876123e+12, 3.520538626605666e+12);
    const Velocity hv = Velocity::from_si(2.411700979939033e+03, -3.024644217319804e+03, -2.449900086844126e+02);
    return {body("Haumea", 267.4, hp, hv),
            body("Namaka", 0.12,
                 hp + Position::from_si(2.117923575673045e+07, 5.998545766923913e+06, -1.132606650049148e+07),
                 hv + Velocity::from_si(-2.695122300908965e+01, -8.481368036922111e+01, -5.418276147615637e+01)),
            body("Hiiaka", 1.115, hp + Position::from_si(3.45584e+07, 2.82146e+07, 1.06127e+07),
                 hv + Velocity::from_si(20.0, -30.0, 5.0))};
}

void expect_states(const std::vector<MultiBodyState>& got, const std::vector<Expected>& want) {
    ASSERT_EQ(got.size(), want.size());
    for (size_t i = 0; i < got.size(); ++i) {
        const auto& b = got[i];
        const double s[6] = {b.position.x_si(), b.position.y_si(), b.position.z_si(),
                             b.velocity.x_si(), b.velocity.y_si(), b.velocity.z_si()};
        EXPECT_EQ(b.name, want[i].name);
        for (int k = 0; k < 6; ++k)
            EXPECT_NEAR(s[k], want[i].state[k], k < 3 ? 1.0 : 1e-6) << b.name << " component " << k;
    }
}

std::vector<MultiBodyState> propagate(const std::vector<MultiBodyState>& system) {
    AstDynConfig cfg;
    cfg.ephemeris_type = EphemerisType::DE441;
    cfg.ephemeris_file = ephemeris_path();
    AstDynEngine engine(cfg);
    MultiBodyPropagator propagator(std::make_shared<RKF78Integrator>(60.0, 1e-12), engine.getEphemeris());
    return propagator.propagate(system, time::EpochTDB::from_mjd(61164.0), time::EpochTDB::from_mjd(61169.5));
}

std::vector<MultiBodyState> relative_system() {
    const Position hp = Position::from_si(-5.513013154703953e+12, -3.563873466876123e+12, 3.520538626605666e+12);
    const Velocity hv = Velocity::from_si(2.411700979939033e+03, -3.024644217319804e+03, -2.449900086844126e+02);
    return {body("Bary", 267.4, hp, hv),
            body("Haumea", 266.3, hp + Position::from_si(-150200.0, -125400.0, -40600.0), hv),
            body("Hiiaka", 1.115, hp + Position::from_si(3.45584e+07, 2.82146e+07, 1.06127e+07), hv),
            body("Namaka", 0.036, hp + Position::from_si(1.72736e+07, -1.1948e+06, -1.36365e+07), hv)};
}

std::vector<MultiBodyState> propagate_relative(std::shared_ptr<Integrator> integrator, double end_mjd) {
    AstDynConfig cfg;
    cfg.ephemeris_type = EphemerisType::DE441;
    cfg.ephemeris_file = ephemeris_path();
    AstDynEngine engine(cfg);
    auto field = std::make_shared<ForceField>(PropagatorSettings(), engine.getEphemeris());
    RelativeMultiBodyPropagator propagator(std::move(integrator), field);
    return propagator.propagate(relative_system(), time::EpochTDB::from_mjd(61164.0),
                                time::EpochTDB::from_mjd(end_mjd));
}

} // namespace

TEST(MultiBodyPropagator, HaumeaWithTwoMoonsMatchesReference) {
    if (!is_readable(ephemeris_path())) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    expect_states(propagate(haumea_system()), {
        {"Haumea", {-0x1.40d53868e727cp+42, -0x1.9f0e8a8ce8376p+41, 0x1.99d4c1efbd2b5p+41,
                    0x1.2d766e88f018dp+11, -0x1.7a149d6017f69p+11, -0x1.e9fae341e9306p+7}},
        {"Namaka", {-0x1.40d51879685e7p+42, -0x1.9f0f904691b79p+41, 0x1.99d3a716b7cc8p+41,
                    0x1.2a17f6b32ba1fp+11, -0x1.84aea3ef927cp+11, -0x1.2b2bf6596d731p+8}},
        {"Hiiaka", {-0x1.40d4905358bfep+42, -0x1.9f0e200e2d97cp+41, 0x1.99d5250835a15p+41,
                    0x1.2ff669c7a1227p+11, -0x1.7dd49ff35b93cp+11, -0x1.dffafa0be9aa9p+7}}});
}

TEST(MultiBodyPropagator, HaumeaWithOneMoonMatchesReference) {
    if (!is_readable(ephemeris_path())) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    auto system = haumea_system();
    system.pop_back();
    expect_states(propagate(system), {
        {"Haumea", {-0x1.40d53868e75afp+42, -0x1.9f0e8a8ce8c3bp+41, 0x1.99d4c1efbd072p+41,
                    0x1.2d766e83e32afp+11, -0x1.7a149d62d4a7bp+11, -0x1.e9fae35a2deb5p+7}},
        {"Namaka", {-0x1.40d51879686f4p+42, -0x1.9f0f904691f09p+41, 0x1.99d3a716b792bp+41,
                    0x1.2a17f6b11ba37p+11, -0x1.84aea3f2a7ddfp+11, -0x1.2b2bf672624a3p+8}}});
}

TEST(RelativeMultiBodyPropagator, HaumeaRk4MatchesReference) {
    if (!is_readable(ephemeris_path())) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    expect_states(propagate_relative(std::make_shared<RK4Integrator>(3600.0), 61169.5), {
        {"Bary", {-0x1.40d5540cd810bp+42, -0x1.9f0eb8b42019cp+41, 0x1.99d4b2fe64452p+41,
                  0x1.2b67dcbbc434dp+11, -0x1.7bcc3d9d7fb4p+11, -0x1.f2e03f7d4e0c2p+7}},
        {"Haumea", {-0x1.40d51d3a69135p+42, -0x1.9f0e5d29cc5e1p+41, 0x1.99d4d0a19503bp+41,
                    0x1.2f872d27d026dp+11, -0x1.785b2c3dd50d5p+11, -0x1.e10c1ea878624p+7}},
        {"Hiiaka", {-0x1.40d4b494b657dp+42, -0x1.9f0db34aaaee4p+41, 0x1.99d512e783046p+41,
                    0x1.2d76659355667p+11, -0x1.7a14a4acdab21p+11, -0x1.e9fb0f5b73d45p+7}},
        {"Namaka", {-0x1.40d4f685360a2p+42, -0x1.9f0e93aa4cf33p+41, 0x1.99d459e7ad503p+41,
                    0x1.2d764aae498f9p+11, -0x1.7a1498e9f5185p+11, -0x1.e9f8f93f0f56cp+7}}});
}

TEST(RelativeMultiBodyPropagator, HaumeaRkf78MatchesReference) {
    if (!is_readable(ephemeris_path())) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    expect_states(propagate_relative(std::make_shared<RKF78Integrator>(60.0, 1e-12), 61166.0), {
        {"Bary", {-0x1.40e1aaff2207dp+42, -0x1.9ef5ebc977dc1p+41, 0x1.99d61c76b6d04p+41,
                  0x1.938c2fcea157dp+10, -0x1.cd4f3506edff7p+11, -0x1.cc8fe3d50fbbfp+8}},
        {"Haumea", {-0x1.40de80d4781b5p+42, -0x1.9ef0a2fdfeff9p+41, 0x1.99d7d2732c54dp+41,
                    0x1.91902f9c736dp+11, -0x1.2682031bde962p+11, -0x1.c8708b83af96p+4}},
        {"Hiiaka", {-0x1.40df92a1f7ad8p+42, -0x1.9ef2710b8b4d3p+41, 0x1.99d74820370c3p+41,
                    0x1.2d766b1ec80cap+11, -0x1.7a14911880a4ep+11, -0x1.e9fcd2e8afdcfp+7}},
        {"Namaka", {-0x1.40dfd491ad49ap+42, -0x1.9ef3516bfb263p+41, 0x1.99d68f1f50533p+41,
                    0x1.2d7669fae2412p+11, -0x1.7a149c5d459cep+11, -0x1.e9fa9c4a0d871p+7}}});
}

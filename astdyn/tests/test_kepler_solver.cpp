/**
 * @file test_kepler_solver.cpp
 * @brief Unit tests for Kepler equation solvers (elliptic, hyperbolic, parabolic edge cases)
 */

#include <algorithm>
#include <gtest/gtest.h>
#include "astdyn/math/kepler_solver.hpp"
#include <cmath>

using namespace astdyn::math;

// ============================================================================
// Elliptic solver
// ============================================================================

TEST(KeplerEllipticTest, CircularOrbit) {
    KeplerSolverOptions opts{0.0};
    auto E = solve_kepler_elliptic(Radian(1.2345), opts);
    ASSERT_TRUE(E.has_value());
    // For e=0: E == M
    EXPECT_NEAR(E->value, 1.2345, 1e-10);
}

TEST(KeplerEllipticTest, EarthEccentricity) {
    // Earth: e = 0.0167, M = 1 rad
    KeplerSolverOptions opts{0.0167};
    auto E = solve_kepler_elliptic(Radian(1.0), opts);
    ASSERT_TRUE(E.has_value());
    // Verify: E - e*sin(E) == M
    double residual = E->value - 0.0167 * std::sin(E->value) - 1.0;
    EXPECT_NEAR(residual, 0.0, 1e-11);
}

TEST(KeplerEllipticTest, HighEccentricity) {
    // e = 0.95 (near-parabolic), M = 0.1 rad
    KeplerSolverOptions opts{0.95};
    auto E = solve_kepler_elliptic(Radian(0.1), opts);
    ASSERT_TRUE(E.has_value());
    double residual = E->value - 0.95 * std::sin(E->value) - 0.1;
    EXPECT_NEAR(residual, 0.0, 1e-11);
}

// Regression: plain Newton from E = M failed for e >= 0.98 at some M
// (259 of 36000 values at e = 0.99) and the caller used E = M silently.
TEST(KeplerEllipticTest, ConvergesForNearParabolicOrbits) {
    for (double e : {0.98, 0.99, 0.995, 0.999}) {
        int failures = 0;
        double worst_residual = 0.0;
        for (int k = 0; k < 36000; ++k) {
            const double M = 2.0 * M_PI * k / 36000.0;
            const auto E = solve_kepler_elliptic(Radian(M), KeplerSolverOptions{e});
            if (!E.has_value()) { ++failures; continue; }
            worst_residual = std::max(worst_residual, std::abs(E->value - e * std::sin(E->value) - M));
        }
        EXPECT_EQ(failures, 0) << "e = " << e;
        EXPECT_LT(worst_residual, 1e-13) << "e = " << e;
    }
}

// Reference: 200-step bisection in Python on [0, 2pi], independent of this code.
TEST(KeplerEllipticTest, MatchesIndependentBisection) {
    struct Case { double e, M, E; };
    for (const auto& c : {Case{0.99, 0.01, 0.342270316491775}, Case{0.999, 0.001, 0.170850956323579},
                          Case{0.98, 3.1, 3.120585498169024}, Case{0.995, 6.2, 5.493229313176686}}) {
        const auto E = solve_kepler_elliptic(Radian(c.M), KeplerSolverOptions{c.e});
        ASSERT_TRUE(E.has_value());
        EXPECT_NEAR(E->value, c.E, 1e-11) << "e = " << c.e << " M = " << c.M;
    }
}

// Regression: at the root the Newton step is zero, E is an end of the
// bracket, and the step was replaced by bisection; for e = 0.01 the solver
// then took 45 steps at M = 183.34 deg and more than 10 for 21480 of 36000 M.
TEST(KeplerEllipticTest, NewtonStepAtTheRootStaysThere) {
    const double e = 0.01;
    const double M = 183.34 * M_PI / 180.0;
    const auto root = solve_kepler_elliptic(Radian(M), KeplerSolverOptions{e});
    ASSERT_TRUE(root.has_value());
    KeplerBracket bracket{0.0, 2.0 * M_PI};
    const double next = bracketed_newton(root->value, M, e, bracket);
    EXPECT_NEAR(next, root->value, 1e-12);
}

TEST(KeplerEllipticTest, FewNewtonStepsForEveryMeanAnomaly) {
    for (double e : {0.01, 0.1, 0.3, 0.6, 0.9}) {
        int worst = 0;
        for (int k = 0; k < 36000; ++k) {
            const double M = 2.0 * M_PI * k / 36000.0;
            KeplerBracket bracket{0.0, 2.0 * M_PI};
            double E = danby_start(M, e, bracket);
            int steps = 1;
            for (;; ++steps) {
                const double next = bracketed_newton(E, M, e, bracket);
                if (std::abs(next - E) < 1e-12 || bracket.hi - bracket.lo < 1e-12) break;
                E = next;
            }
            worst = std::max(worst, steps);
        }
        EXPECT_LE(worst, 15) << "e = " << e;
    }
}

TEST(KeplerEllipticTest, RejectsHyperbolicEccentricity) {
    KeplerSolverOptions opts{1.5};
    auto E = solve_kepler_elliptic(Radian(1.0), opts);
    EXPECT_FALSE(E.has_value());
}

TEST(KeplerEllipticTest, RejectsParabolicEccentricity) {
    KeplerSolverOptions opts{1.0};
    auto E = solve_kepler_elliptic(Radian(1.0), opts);
    EXPECT_FALSE(E.has_value());
}

TEST(KeplerEllipticTest, ZeroMeanAnomaly) {
    KeplerSolverOptions opts{0.5};
    auto E = solve_kepler_elliptic(Radian(0.0), opts);
    ASSERT_TRUE(E.has_value());
    EXPECT_NEAR(E->value, 0.0, 1e-12);
}

TEST(KeplerEllipticTest, FullCircle) {
    // M = 2π should wrap to E ≈ 0
    KeplerSolverOptions opts{0.3};
    auto E = solve_kepler_elliptic(Radian(2.0 * M_PI), opts);
    ASSERT_TRUE(E.has_value());
    double residual = E->value - 0.3 * std::sin(E->value);
    EXPECT_NEAR(std::fmod(residual, 2.0 * M_PI), 0.0, 1e-10);
}

// ============================================================================
// Hyperbolic solver
// ============================================================================

TEST(KeplerHyperbolicTest, BasicConvergence) {
    // e = 2.0, Mh = 1.0 — should converge
    KeplerSolverOptions opts{2.0};
    auto H = solve_kepler_hyperbolic(1.0, opts);
    ASSERT_TRUE(H.has_value());
    double residual = 2.0 * std::sinh(*H) - *H - 1.0;
    EXPECT_NEAR(residual, 0.0, 1e-11);
}

TEST(KeplerHyperbolicTest, SmallMhNearPerihelion) {
    // Mh ≈ 0: H ≈ Mh/(e-1)
    KeplerSolverOptions opts{1.5};
    auto H = solve_kepler_hyperbolic(0.01, opts);
    ASSERT_TRUE(H.has_value());
    double residual = 1.5 * std::sinh(*H) - *H - 0.01;
    EXPECT_NEAR(residual, 0.0, 1e-11);
}

TEST(KeplerHyperbolicTest, LargeMh) {
    // Large Mh tests logarithmic initial guess
    KeplerSolverOptions opts{1.2};
    auto H = solve_kepler_hyperbolic(50.0, opts);
    ASSERT_TRUE(H.has_value());
    double residual = 1.2 * std::sinh(*H) - *H - 50.0;
    EXPECT_NEAR(residual, 0.0, 1e-8);
}

TEST(KeplerHyperbolicTest, NegativeMh) {
    // Negative hyperbolic mean anomaly (approaching from other side)
    KeplerSolverOptions opts{2.0};
    auto H_pos = solve_kepler_hyperbolic( 2.0, opts);
    auto H_neg = solve_kepler_hyperbolic(-2.0, opts);
    ASSERT_TRUE(H_pos.has_value());
    ASSERT_TRUE(H_neg.has_value());
    EXPECT_NEAR(*H_pos, -*H_neg, 1e-11); // Antisymmetry
}

TEST(KeplerHyperbolicTest, RejectsEllipticEccentricity) {
    KeplerSolverOptions opts{0.9};
    auto H = solve_kepler_hyperbolic(1.0, opts);
    EXPECT_FALSE(H.has_value());
}

TEST(KeplerHyperbolicTest, RejectsParabolicEccentricity) {
    KeplerSolverOptions opts{1.0};
    auto H = solve_kepler_hyperbolic(1.0, opts);
    EXPECT_FALSE(H.has_value());
}

TEST(KeplerHyperbolicTest, ZeroMh) {
    // H == 0 when Mh == 0 (at perihelion)
    KeplerSolverOptions opts{3.0};
    auto H = solve_kepler_hyperbolic(0.0, opts);
    ASSERT_TRUE(H.has_value());
    EXPECT_NEAR(*H, 0.0, 1e-12);
}

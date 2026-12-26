#ifndef ASTDYN_MATH_KEPLER_SOLVER_HPP
#define ASTDYN_MATH_KEPLER_SOLVER_HPP

#include "astdyn/core/units.hpp"
#include "trigonometry.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/math/KeplerSolverConstants.hpp"
#include "astdyn/math/MathTolerances.hpp"
#include <cmath>
#include <optional>

namespace astdyn::math {

using core::Radian;

/**
 * @brief Parameters for Kepler equation solver to keep function arguments <= 3.
 */
struct KeplerSolverOptions {
    const double eccentricity;
    const double tolerance = KEPLER_DEFAULT_TOLERANCE;
    const int max_iterations = KEPLER_DEFAULT_MAX_ITERATIONS;
};

/**
 * @brief Computes a Newton-Raphson step for Kepler's equation:
 * E - e*sin(E) - M = 0.
 * @return delta The adjustment to be applied to E.
 */
[[nodiscard]] constexpr double kepler_newton_step(const double E_val,
                                                  const double M_val,
                                                  const double e_val) noexcept {
    const double f_val = E_val - e_val * std::sin(E_val) - M_val;
    const double f_prime = 1.0 - e_val * std::cos(E_val);
    return -f_val / f_prime;
}

/// Interval [lo, hi] that holds the root of Kepler's equation.
struct KeplerBracket {
    double lo;
    double hi;

    [[nodiscard]] constexpr double midpoint() const noexcept {
        return (lo + hi) / 2.0;
    }
    [[nodiscard]] constexpr bool contains(double x) const noexcept {
        return x > lo && x < hi;
    }
};

/// Danby's starter E0 = M + 0.85 e sign(sin M), kept inside the bracket.
[[nodiscard]] constexpr double danby_start(
    double M_val, double e_val, const KeplerBracket& bracket) noexcept {
    const double sign = std::sin(M_val) >= 0.0 ? 1.0 : -1.0;
    const double E_val = M_val + DANBY_STARTER_FACTOR * e_val * sign;
    return bracket.contains(E_val) ? E_val : bracket.midpoint();
}

/// Newton step from E that also shrinks the bracket: f(E) > 0 means E is
/// past the root. A step leaving the bracket is replaced by bisection. A step
/// that rounds to zero means E is the root: E is then an end of the bracket,
/// and before 2026-12-17 it was bisected away, 40 more steps for half the M.
[[nodiscard]] constexpr double bracketed_newton(
    double E_val, double M_val, double e_val, KeplerBracket& bracket) noexcept {
    const double f_val = E_val - e_val * std::sin(E_val) - M_val;
    if (f_val > 0.0)
        bracket.hi = E_val;
    else
        bracket.lo = E_val;
    const double f_prime = 1.0 - e_val * std::cos(E_val);
    const double next = E_val - f_val / f_prime;
    if (next == E_val || bracket.contains(next)) return next;
    return bracket.midpoint();
}

/// One last Newton step: quadratic convergence takes the residual from
/// ~tolerance down to rounding level. @p E is within tolerance of the root
/// and f' >= 1 - e > 0, so the step cannot leave its neighbourhood.
[[nodiscard]] constexpr double polished_root(double E_val, double M_val,
                                             double e_val) noexcept {
    const double f_val = E_val - e_val * std::sin(E_val) - M_val;
    return E_val - f_val / (1.0 - e_val * std::cos(E_val));
}

/// Root of Kepler's equation from @p E_val, by Newton steps kept in
/// @p bracket.
[[nodiscard]] constexpr double bracketed_root(
    double E_val, double M_val, const KeplerSolverOptions& options,
    KeplerBracket bracket) noexcept {
    // Bisection halves the bracket at least every other step: 200 steps cover
    // 2pi down to far below double precision whatever max_iterations says.
    const int max_steps = options.max_iterations > KEPLER_MIN_BRACKET_STEPS
                              ? options.max_iterations
                              : KEPLER_MIN_BRACKET_STEPS;
    for (int iter = 0; iter < max_steps; ++iter) {
        const double next =
            bracketed_newton(E_val, M_val, options.eccentricity, bracket);
        if (std::abs(next - E_val) < options.tolerance ||
            bracket.hi - bracket.lo < options.tolerance)
            return polished_root(next, M_val, options.eccentricity);
        E_val = next;
    }
    return E_val;
}

/**
 * @brief Solves Kepler's equation for elliptic orbits (e < 1.0).
 *
 * Newton-Raphson safeguarded by bisection on [0, 2pi]: f(E) = E - e sinE - M
 * is increasing (f' = 1 - e cosE > 0) with f(0) <= 0 <= f(2pi), so the bracket
 * always holds the root and every step either shrinks it or bisects it. Plain
 * Newton from E = M did not converge for e >= 0.98 at some M (measured: 259 of
 * 36000 values at e = 0.99), and the caller then used E = M silently.
 *
 * @param M Mean anomaly in Radians.
 * @param options Solver options (eccentricity, tolerance, max_iterations).
 * @return std::optional<Radian> Eccentric anomaly in [0, 2pi), or empty if e is
 * not in [0, 1).
 */
[[nodiscard]] constexpr std::optional<Radian> solve_kepler_elliptic(
    const Radian M, const KeplerSolverOptions& options) noexcept {
    const double M_val = wrap_to_2pi(M).value;
    const double e_val = options.eccentricity;
    if (!(e_val >= 0.0 && e_val < 1.0)) return std::nullopt;

    KeplerBracket bracket{0.0, constants::TWO_PI};
    const double E_val = danby_start(M_val, e_val, bracket);
    return Radian(bracketed_root(E_val, M_val, options, bracket));
}

/// Initial guess: for small |Mh|, H = Mh/(e-1); for large |Mh|,
/// H = sign(Mh) log(2|Mh|/e + 1.8).
[[nodiscard]] inline double hyperbolic_start(double Mh, double e) noexcept {
    if (std::abs(Mh) < 1.0) return Mh / (e - 1.0);
    return std::copysign(
        std::log(2.0 * std::abs(Mh) / e + HYPERBOLIC_STARTER_OFFSET), Mh);
}

/**
 * @brief Solves the hyperbolic Kepler equation for hyperbolic orbits (e > 1).
 *
 * Solves: e * sinh(H) - H = Mh,  where Mh is the hyperbolic mean anomaly.
 * Uses Newton-Raphson iteration:
 * H_new = H - (e*sinh(H) - H - Mh) / (e*cosh(H) - 1)
 *
 * @param Mh Hyperbolic mean anomaly (dimensionless).
 * @param options Solver options (eccentricity must be > 1, tolerance,
 * max_iterations).
 * @return std::optional<double> Hyperbolic eccentric anomaly H, or empty if
 * failed / e <= 1.
 */
[[nodiscard]] inline std::optional<double> solve_kepler_hyperbolic(
    const double Mh, const KeplerSolverOptions& options) noexcept {
    const double e = options.eccentricity;
    if (e <= 1.0) return std::nullopt;  // Guard: only for hyperbolic orbits

    double H = hyperbolic_start(Mh, e);
    for (int iter = 0; iter < options.max_iterations; ++iter) {
        const double f_prime = e * std::cosh(H) - 1.0;
        if (std::abs(f_prime) < SINGULARITY_THRESHOLD)
            return std::nullopt;  // Degenerate
        const double delta = -(e * std::sinh(H) - H - Mh) / f_prime;
        H += delta;
        if (std::abs(delta) < options.tolerance) {
            return H;
        }
    }
    return std::nullopt;  // Did not converge
}

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_KEPLER_SOLVER_HPP

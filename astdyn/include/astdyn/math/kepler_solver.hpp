#ifndef ASTDYN_MATH_KEPLER_SOLVER_HPP
#define ASTDYN_MATH_KEPLER_SOLVER_HPP

#include "astdyn/core/units.hpp"
#include "trigonometry.hpp"
#include <cmath>
#include <optional>

namespace astdyn::math {

using core::Radian;

/**
 * @brief Parameters for Kepler equation solver to keep function arguments <= 3.
 */
struct KeplerSolverOptions {
    const double eccentricity;
    const double tolerance = 1e-12;
    const int max_iterations = 100;
};

/**
 * @brief Computes a Newton-Raphson step for Kepler's equation: E - e*sin(E) - M
 * = 0.
 * @return delta The adjustment to be applied to E.
 */
[[nodiscard]] constexpr double kepler_newton_step(const double E_val,
                                                  const double M_val,
                                                  const double e_val) noexcept {
    const double f_val = E_val - e_val * std::sin(E_val) - M_val;
    const double f_prime = 1.0 - e_val * std::cos(E_val);
    return -f_val / f_prime;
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

    constexpr double TWO_PI = 2.0 * 3.14159265358979323846;
    double lo = 0.0, hi = TWO_PI;
    // Danby's starter: E0 = M + 0.85 e sign(sin M), inside the bracket.
    double E_val = M_val + 0.85 * e_val * (std::sin(M_val) >= 0.0 ? 1.0 : -1.0);
    if (!(E_val > lo && E_val < hi)) E_val = 0.5 * (lo + hi);

    // Bisection halves the bracket at least every other step: 200 steps cover
    // 2pi down to far below double precision whatever max_iterations says.
    const int max_steps =
        options.max_iterations > 200 ? options.max_iterations : 200;
    for (int iter = 0; iter < max_steps; ++iter) {
        const double f_val = E_val - e_val * std::sin(E_val) - M_val;
        if (f_val > 0.0)
            hi = E_val;
        else
            lo = E_val;
        const double f_prime = 1.0 - e_val * std::cos(E_val);
        double next = E_val - f_val / f_prime;
        if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
        if (std::abs(next - E_val) < options.tolerance ||
            hi - lo < options.tolerance) {
            // One last Newton step: quadratic convergence takes the residual
            // from ~tolerance down to rounding level.
            const double f_next = next - e_val * std::sin(next) - M_val;
            const double polished =
                next - f_next / (1.0 - e_val * std::cos(next));
            // next is within tolerance of the root and f' >= 1 - e > 0, so the
            // step cannot leave the neighbourhood of the root.
            return Radian(polished);
        }
        E_val = next;
    }
    return Radian(E_val);
}

/**
 * @brief Solves the hyperbolic Kepler equation for hyperbolic orbits (e > 1).
 *
 * Solves: e * sinh(H) - H = Mh,  where Mh is the hyperbolic mean anomaly.
 * Uses Newton-Raphson iteration: H_new = H - (e*sinh(H) - H - Mh) / (e*cosh(H)
 * - 1)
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

    // Initial guess: for small |Mh|, H ≈ Mh/(e-1); for large |Mh|, H ≈
    // sign(Mh)*log(2|Mh|/e).
    double H;
    if (std::abs(Mh) < 1.0) {
        H = Mh / (e - 1.0);
    } else {
        H = std::copysign(std::log(2.0 * std::abs(Mh) / e + 1.8), Mh);
    }

    for (int iter = 0; iter < options.max_iterations; ++iter) {
        const double f = e * std::sinh(H) - H - Mh;
        const double f_prime = e * std::cosh(H) - 1.0;
        if (std::abs(f_prime) < 1e-15) return std::nullopt;  // Degenerate
        const double delta = -f / f_prime;
        H += delta;
        if (std::abs(delta) < options.tolerance) {
            return H;
        }
    }
    return std::nullopt;  // Did not converge
}

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_KEPLER_SOLVER_HPP

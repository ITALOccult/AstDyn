#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "observations.h"
#include "astdyn/math/CosSin.hpp"
#include <array>
#include <vector>
#include <cmath>
#include <stdexcept>

namespace orbfit {

// ─────────────────────────────────────────────────────────────
//  Gauss method for initial orbit determination from 3 observations
//  Returns Keplerian elements at epoch of middle observation
//
//  Reference: Gauss 1809 / Boulet 1991 / Milani-Gronchi 2010 §2
// ─────────────────────────────────────────────────────────────

// Direction cosines from RA/Dec (ecliptic, after rotating equatorial→ecliptic)
inline Vec3 radec_to_ecliptic_dir(double ra, double dec) {
    const auto [ce, se] = astdyn::math::cos_sin(OBLIQUITY_DEG * DEG2RAD);
    const Vec3 equatorial(std::cos(dec) * std::cos(ra),
                          std::cos(dec) * std::sin(ra), std::sin(dec));
    // Rotate equatorial → ecliptic: R_x(+eps)
    return Vec3(equatorial.x, ce * equatorial.y + se * equatorial.z,
                -se * equatorial.y + ce * equatorial.z);
}

struct GaussSolution {
    OrbitalElements elements;
    double rms_init;  // [arcsec], computed on 3 input obs
    bool converged;
};

/// Lines of sight L, observer positions R and times of the three
/// observations, with tau1 = t1 - t2, tau3 = t3 - t2, tau = tau3 - tau1.
struct GaussSetup {
    std::array<Vec3, IOD_OBSERVATION_COUNT> L;
    std::array<Vec3, IOD_OBSERVATION_COUNT> R;
    std::array<double, IOD_OBSERVATION_COUNT> t;
    double tau1 = 0.0, tau3 = 0.0, tau = 0.0;
};

inline GaussSetup gauss_setup(const Observation& obs1, const Observation& obs2,
                              const Observation& obs3) {
    GaussSetup g;
    g.L = {radec_to_ecliptic_dir(obs1.ra, obs1.dec),
           radec_to_ecliptic_dir(obs2.ra, obs2.dec),
           radec_to_ecliptic_dir(obs3.ra, obs3.dec)};
    g.R = {obs1.obs_pos, obs2.obs_pos, obs3.obs_pos};
    g.t = {obs1.t_obs, obs2.t_obs, obs3.t_obs};
    g.tau1 = g.t[0] - g.t[1];
    g.tau3 = g.t[2] - g.t[1];
    g.tau = g.tau3 - g.tau1;
    return g;
}

/// D0 = L1 . (L2 x L3) and D(i, j) = R_i . p_j, with p1 = L2 x L3,
/// p2 = L1 x L3, p3 = L1 x L2.
struct GaussDeterminants {
    double D0 = 0.0;
    std::array<std::array<double, IOD_OBSERVATION_COUNT>,
               IOD_OBSERVATION_COUNT>
        D{};
};

inline GaussDeterminants gauss_determinants(const GaussSetup& g) {
    const std::array<Vec3, IOD_OBSERVATION_COUNT> p = {
        g.L[1].cross(g.L[2]), g.L[0].cross(g.L[2]), g.L[0].cross(g.L[1])};
    GaussDeterminants d;
    d.D0 = g.L[0].dot(p[0]);
    if (std::abs(d.D0) < GAUSS_COPLANAR_THRESHOLD)
        throw std::runtime_error("Gauss: observations nearly coplanar");
    for (int i = 0; i < IOD_OBSERVATION_COUNT; i++)
        for (int j = 0; j < IOD_OBSERVATION_COUNT; j++)
            d.D[i][j] = g.R[i].dot(p[j]);
    return d;
}

/// Coefficients of the Gauss-Lagrange equation r^8 + a r^6 + b r^3 + c = 0.
struct GaussLagrangePolynomial {
    double a = 0.0, b = 0.0, c = 0.0;

    double value(double r) const {
        double r3 = r * r * r, r6 = r3 * r3, r8 = r6 * r * r;
        return r8 + a * r6 + b * r3 + c;
    }
    double derivative(double r) const {
        double r2 = r * r, r5 = r2 * r2 * r, r7 = r5 * r2;
        return GAUSS_POLY_R8 * r7 + GAUSS_POLY_R6 * a * r5 +
               GAUSS_POLY_R3 * b * r2;
    }
};

/// Positive root by Newton from 2 AU, kept above GAUSS_MIN_RADIUS_AU.
inline double gauss_lagrange_root(const GaussLagrangePolynomial& poly) {
    double r2 = 2.0;  // initial guess [AU]
    for (int it = 0; it < GAUSS_NEWTON_MAX_ITERATIONS; it++) {
        double f = poly.value(r2), df = poly.derivative(r2);
        if (std::abs(df) < GAUSS_DERIVATIVE_FLOOR) break;
        double dr = -f / df;
        r2 += dr;
        r2 = std::max(r2, GAUSS_MIN_RADIUS_AU);
        if (std::abs(dr) < GAUSS_RADIUS_TOLERANCE_AU) break;
    }
    return r2;
}

/// Middle-observation coefficients: rho2 = A + mu B / r2^3, and the
/// Gauss-Lagrange polynomial they define.
struct GaussMiddle {
    double A = 0.0, B = 0.0;
    GaussLagrangePolynomial poly;
};

/// Coefficients of the truncated f and g series of one outer observation.
struct GaussSeries {
    double A = 0.0;
    double B = 0.0;
};

/// Series of the observation @p tau_i away from the middle one.
inline GaussSeries gauss_series(double tau_i, double tau) {
    return {tau_i / tau, (1.0 / GAUSS_SERIES_DENOMINATOR) *
                             (tau * tau - tau_i * tau_i) * tau_i / tau};
}

inline GaussMiddle gauss_middle(const GaussSetup& g,
                                const GaussDeterminants& d) {
    // The first observation takes the interval of the third and vice versa.
    const GaussSeries first = gauss_series(g.tau3, g.tau);
    const GaussSeries third = gauss_series(g.tau1, g.tau);
    GaussMiddle m;
    m.A = (first.A * d.D[1][0] - d.D[1][1] - third.A * d.D[1][2]) / (-d.D0);
    m.B = (first.B * d.D[1][0] + third.B * d.D[1][2]) / (-d.D0);
    double E = g.R[1].dot(g.L[1]);
    m.poly = {-(m.A * m.A + 2 * m.A * E + g.R[1].norm2()),
              -2 * GM_SUN * m.B * (m.A + E), -(GM_SUN * GM_SUN) * (m.B * m.B)};
    return m;
}

/// Determinants and intervals that give the range of an outer observation.
struct GaussOuter {
    double far_D = 0.0;     ///< determinant of the opposite observation
    double middle_D = 0.0;  ///< determinant of the middle observation
    double own_D = 0.0;     ///< determinant of the observation itself
    double own_tau = 0.0;   ///< interval of the observation itself
    double far_tau = 0.0;   ///< interval of the opposite observation
};

/// Range of an outer observation times the determinant D0; @p r2 is the
/// distance from the Sun at the middle observation.
inline double gauss_outer_range(const GaussOuter& o, double tau, double r2) {
    const double geometry =
        GAUSS_SERIES_DENOMINATOR *
        (o.far_D * o.own_tau / o.far_tau + o.middle_D * tau / o.far_tau) * r2 *
        r2 * r2;
    const double gravity =
        GM_SUN * o.far_D * (tau * tau - o.own_tau * o.own_tau) / o.far_tau;
    const double six_r3 = GAUSS_SERIES_DENOMINATOR * r2 * r2 * r2;
    return (geometry + gravity) /
               (six_r3 + GM_SUN * (tau * tau - o.far_tau * o.far_tau)) -
           o.own_D;
}

/// Topocentric ranges of the three observations for heliocentric r2.
inline std::array<double, IOD_OBSERVATION_COUNT> gauss_ranges(
    const GaussSetup& g, const GaussDeterminants& d, const GaussMiddle& m,
    double r2) {
    const GaussOuter first{d.D[2][0], d.D[1][0], d.D[0][0], g.tau1, g.tau3};
    const GaussOuter third{d.D[0][2], -d.D[1][2], d.D[2][2], g.tau3, g.tau1};
    return {gauss_outer_range(first, g.tau, r2) / d.D0,
            m.A + GM_SUN * m.B / (r2 * r2 * r2),
            gauss_outer_range(third, g.tau, r2) / d.D0};
}

/// Herrick-Gibbs weight 1 / (dt_a dt_b) + mu / (12 r^3).
inline double herrick_gibbs_weight(double dt_a, double dt_b, double r) {
    return 1.0 / (dt_a * dt_b) +
           GM_SUN / (HERRICK_GIBBS_DENOMINATOR * r * r * r);
}

/// Herrick-Gibbs velocity at the middle position @p r[1].
inline Vec3 herrick_gibbs_velocity(
    const std::array<Vec3, IOD_OBSERVATION_COUNT>& r,
    const std::array<double, IOD_OBSERVATION_COUNT>& t) {
    double dt31 = t[2] - t[0], dt21 = t[1] - t[0], dt32 = t[2] - t[1];
    return r[0] * (-dt32 * herrick_gibbs_weight(dt21, dt31, r[0].norm())) +
           r[1] * ((dt32 - dt21) *
                   herrick_gibbs_weight(dt21, dt32, r[1].norm())) +
           r[2] * (dt21 * herrick_gibbs_weight(dt32, dt31, r[2].norm()));
}

/// State at the middle observation of the orbit through the three of @p g.
inline StateVector gauss_middle_state(const GaussSetup& g) {
    const GaussDeterminants d = gauss_determinants(g);
    const GaussMiddle m = gauss_middle(g, d);
    const auto rho = gauss_ranges(g, d, m, gauss_lagrange_root(m.poly));
    const std::array<Vec3, IOD_OBSERVATION_COUNT> r = {
        g.R[0] + g.L[0] * rho[0], g.R[1] + g.L[1] * rho[1],
        g.R[2] + g.L[2] * rho[2]};
    StateVector sv2;
    sv2.pos = r[1];
    sv2.vel = herrick_gibbs_velocity(r, g.t);
    sv2.epoch = g.t[1];
    return sv2;
}

inline GaussSolution gauss_iod(const Observation& obs1, const Observation& obs2,
                               const Observation& obs3) {
    OrbitalElements el =
        state_to_elements(gauss_middle_state(gauss_setup(obs1, obs2, obs3)));

    // Quick residual check, two-body for speed
    std::vector<Observation> three{obs1, obs2, obs3};
    IntegratorOptions iopt;
    iopt.perturbers = false;
    return {el, compute_rms(el, three, iopt), true};
}

/// Position-like quantity and its first two derivatives at t2, by
/// quadratic interpolation of three samples.
inline std::array<Vec3, IOD_OBSERVATION_COUNT> interpolate_at_middle(
    const std::array<Vec3, IOD_OBSERVATION_COUNT>& f, double t2, double tau1,
    double tau3) {
    Vec3 fdot = (f[2] - f[0]) * (1.0 / (tau3 - tau1)) -
                (f[0] + f[2] - f[1] * 2.0) * (t2 / (tau3 * tau3 - tau1 * tau1));
    Vec3 fddot =
        (f[0] - f[1] * 2.0 + f[2]) * (2.0 / ((tau3 - tau1) * (tau3 - tau1)));
    return {f[1], fdot, fddot};
}

/// Determinant of the line of sight and its two derivatives at the middle
/// observation: null when the method cannot be used.
inline double laplace_determinant(const GaussSetup& g) {
    const auto [L, Ldot, Lddot] =
        interpolate_at_middle(g.L, g.t[1], g.tau1, g.tau3);
    return L.dot(Ldot.cross(Lddot));
}

// ─────────────────────────────────────────────────────────────
//  Laplace method — alternative IOD using angular acceleration
//  Useful when observations span only 1–2 days
//
//  Only the degeneracy test of Laplace's method is implemented: when the
//  lines of sight and their derivatives are not coplanar the orbit is
//  computed with gauss_iod. The direct solution of the eighth-degree
//  equation is future work.
// ─────────────────────────────────────────────────────────────
inline GaussSolution laplace_iod(const Observation& obs1,
                                 const Observation& obs2,
                                 const Observation& obs3) {
    const double D0 = laplace_determinant(gauss_setup(obs1, obs2, obs3));
    if (std::abs(D0) < LAPLACE_DEGENERATE_THRESHOLD)
        throw std::runtime_error("Laplace: degenerate configuration");
    return gauss_iod(obs1, obs2, obs3);
}

// ─────────────────────────────────────────────────────────────
//  Select 3 well-separated observations for IOD from a larger set
// ─────────────────────────────────────────────────────────────
inline std::array<int, IOD_OBSERVATION_COUNT> select_iod_obs(
    const std::vector<Observation>& obs) {
    if (obs.size() < IOD_OBSERVATION_COUNT)
        throw std::runtime_error("Need at least 3 observations");
    // Pick first, middle, last (maximise time baseline)
    int n = obs.size();
    return {0, n / 2, n - 1};
}

}  // namespace orbfit

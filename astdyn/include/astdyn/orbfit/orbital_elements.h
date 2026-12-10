#pragma once
#include "constants.h"
#include "linalg.h"
#include <cmath>
#include <stdexcept>

namespace orbfit {

// ─────────────────────────────────────────────────────────────
//  Orbital elements (Keplerian, heliocentric J2000 ecliptic)
// ─────────────────────────────────────────────────────────────
struct OrbitalElements {
    double a;      // semi-major axis  [AU]
    double e;      // eccentricity     [dimensionless]
    double i;      // inclination      [rad]
    double Omega;  // longitude of ascending node [rad]
    double omega;  // argument of perihelion       [rad]
    double M0;     // mean anomaly at epoch        [rad]
    double epoch;  // reference epoch  [JD]

    // Derived
    double n() const {  // mean motion [rad/day]
        return std::sqrt(GM_SUN / (a * a * a));
    }
    double T() const {  // orbital period [day]
        return 2.0 * M_PI / n();
    }
    double q() const { return a * (1.0 - e); }  // perihelion distance [AU]
    double Q() const { return a * (1.0 + e); }  // aphelion distance   [AU]
};

// ─────────────────────────────────────────────────────────────
//  State vector: position + velocity (heliocentric, AU, AU/day)
// ─────────────────────────────────────────────────────────────
struct StateVector {
    Vec3 pos;      // [AU]
    Vec3 vel;      // [AU/day]
    double epoch;  // [JD]
};

// ─────────────────────────────────────────────────────────────
//  Solve Kepler's equation  M = E - e sin E  for E
//  Uses Halley's method — converges in ~3 iterations
// ─────────────────────────────────────────────────────────────
inline double solve_kepler(double M, double e,
                           double tol = KEPLER_TOLERANCE) {
    // Normalise M to [0, 2pi)
    M = std::fmod(M, 2.0 * M_PI);
    if (M < 0) M += 2.0 * M_PI;

    // Initial guess
    double E = (e < KEPLER_HIGH_ECCENTRICITY) ? M : M_PI;

    for (int it = 0; it < KEPLER_MAX_ITERATIONS; it++) {
        double sinE = std::sin(E);
        double cosE = std::cos(E);
        double f = E - e * sinE - M;
        double fp = 1.0 - e * cosE;
        double fpp = e * sinE;
        double dE = -f * fp / (fp * fp - f * fpp / 2.0);  // Halley
        E += dE;
        if (std::abs(dE) < tol) break;
    }
    return E;
}

/// Unit vectors of the perifocal frame (P to perihelion, Q 90 deg ahead)
/// in the ecliptic: Rz(-Omega) Rx(-i) Rz(-omega).
struct PerifocalAxes {
    Vec3 P;
    Vec3 Q;
};

inline PerifocalAxes perifocal_axes(const OrbitalElements& el) {
    double cO = std::cos(el.Omega), sO = std::sin(el.Omega);
    double ci = std::cos(el.i), si = std::sin(el.i);
    double co = std::cos(el.omega), so = std::sin(el.omega);
    return {Vec3(cO * co - sO * so * ci, sO * co + cO * so * ci, so * si),
            Vec3(-cO * so - sO * co * ci, -sO * so + cO * co * ci, co * si)};
}

/// x P + y Q, component by component.
inline Vec3 from_perifocal(const PerifocalAxes& axes, double x, double y) {
    return Vec3(axes.P.x * x + axes.Q.x * y, axes.P.y * x + axes.Q.y * y,
                axes.P.z * x + axes.Q.z * y);
}

// ─────────────────────────────────────────────────────────────
//  Keplerian elements → state vector
// ─────────────────────────────────────────────────────────────
inline StateVector elements_to_state(const OrbitalElements& el, double t) {
    double dt = t - el.epoch;
    double M = el.M0 + el.n() * dt;
    double E = solve_kepler(M, el.e);

    double sinE = std::sin(E);
    double cosE = std::cos(E);
    double sqrt1e2 = std::sqrt(1.0 - el.e * el.e);
    // Velocity factor in the orbital plane
    double fac = el.a * el.n() / (1.0 - el.e * cosE);

    const PerifocalAxes axes = perifocal_axes(el);
    StateVector sv;
    sv.epoch = t;
    sv.pos = from_perifocal(axes, el.a * (cosE - el.e), el.a * sqrt1e2 * sinE);
    sv.vel = from_perifocal(axes, -fac * sinE, fac * sqrt1e2 * cosE);
    return sv;
}

/// acos of @p x clamped to [-1, 1].
inline double clamped_acos(double x) {
    return std::acos(std::max(-1.0, std::min(1.0, x)));
}

/// Angle in [0, 2pi) from its cosine, mirrored when @p is_negative_side.
inline double full_turn_angle(double cosine, bool is_negative_side) {
    const double angle = clamped_acos(cosine);
    return is_negative_side ? 2.0 * M_PI - angle : angle;
}

/// Eccentricity vector and the angles measured from it and from the node.
struct OrbitOrientation {
    double Omega = 0.0;
    double omega = 0.0;
    double f = 0.0;  ///< true anomaly
};

inline OrbitOrientation orientation_of(const StateVector& sv, const Vec3& h,
                                       const Vec3& ecc) {
    const Vec3 N = Vec3(0, 0, 1).cross(h);  // node vector
    const double Nabs = N.norm();
    const double e = ecc.norm();
    const bool has_node = Nabs > NODE_THRESHOLD;
    const bool is_eccentric = e > CIRCULAR_THRESHOLD;
    OrbitOrientation o;
    if (has_node) o.Omega = full_turn_angle(N.x / Nabs, N.y < 0);
    if (has_node && is_eccentric)
        o.omega = full_turn_angle(N.dot(ecc) / (Nabs * e), ecc.z < 0);
    if (is_eccentric)
        o.f = full_turn_angle(ecc.dot(sv.pos) / (e * sv.pos.norm()),
                              sv.pos.dot(sv.vel) < 0);
    return o;
}

/// Mean anomaly from the true anomaly @p f.
inline double mean_from_true_anomaly(double f, double e) {
    double E =
        2.0 * std::atan(std::sqrt((1.0 - e) / (1.0 + e)) * std::tan(f / 2.0));
    if (E < 0) E += 2.0 * M_PI;
    return E - e * std::sin(E);
}

// ─────────────────────────────────────────────────────────────
//  State vector → Keplerian elements  (two-body, heliocentric)
// ─────────────────────────────────────────────────────────────
inline OrbitalElements state_to_elements(const StateVector& sv) {
    const Vec3& r = sv.pos;
    const Vec3& v = sv.vel;
    double rv = r.norm();
    double vv = v.norm();
    Vec3 h = r.cross(v);  // angular momentum
    double mu = GM_SUN;
    Vec3 ecc = (r * (vv * vv - mu / rv) - v * (r.dot(v))) / mu;
    double xi = vv * vv / 2.0 - mu / rv;  // specific energy
    const OrbitOrientation o = orientation_of(sv, h, ecc);

    OrbitalElements el;
    el.a = -mu / 2.0 / xi;
    el.e = ecc.norm();
    el.i = clamped_acos(h.z / h.norm());
    el.Omega = o.Omega;
    el.omega = o.omega;
    el.M0 = mean_from_true_anomaly(o.f, el.e);
    el.epoch = sv.epoch;
    return el;
}

}  // namespace orbfit

#pragma once
#include "constants.h"
#include "linalg.h"
#include "astdyn/math/CosSin.hpp"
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

/// Halley correction to the eccentric anomaly @p E of Kepler's equation.
inline double halley_correction(double E, double M, double e) {
    double sinE = std::sin(E);
    double f = E - e * sinE - M;
    double fp = 1.0 - e * std::cos(E);
    double fpp = e * sinE;
    return -f * fp / (fp * fp - f * fpp / 2.0);
}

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
        double dE = halley_correction(E, M, e);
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
    const double M = el.M0 + el.n() * (t - el.epoch);
    const auto E = astdyn::math::cos_sin(solve_kepler(M, el.e));
    double sqrt1e2 = std::sqrt(1.0 - el.e * el.e);
    // Velocity factor in the orbital plane
    double fac = el.a * el.n() / (1.0 - el.e * E.cos);

    const PerifocalAxes axes = perifocal_axes(el);
    return {from_perifocal(axes, el.a * (E.cos - el.e), el.a * sqrt1e2 * E.sin),
            from_perifocal(axes, -fac * E.sin, fac * sqrt1e2 * E.cos), t};
}

/// acos of @p x clamped to [-1, 1].
inline double clamped_acos(double x) {
    return std::acos(std::max(-1.0, std::min(1.0, x)));
}

/// Which half turn an angle is in: [0, pi], or its mirror image.
enum class HalfTurn { FIRST, SECOND };

/// The second half turn for a negative @p side, else the first.
inline HalfTurn half_turn_of(double side) {
    return side < 0 ? HalfTurn::SECOND : HalfTurn::FIRST;
}

/// Angle in [0, 2pi) from its cosine and its half turn.
inline double full_turn_angle(double cosine, HalfTurn half) {
    const double angle = clamped_acos(cosine);
    return half == HalfTurn::SECOND ? 2.0 * M_PI - angle : angle;
}

/// Angle in [0, 2pi) from its cosine, mirrored when @p is_negative_side.
[[deprecated(
    "use full_turn_angle(cosine, HalfTurn); will be removed by 2027-03-01")]]
// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
inline double full_turn_angle(double cosine, bool is_negative_side) {
    return full_turn_angle(
        cosine, is_negative_side ? HalfTurn::SECOND : HalfTurn::FIRST);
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
    OrbitOrientation o;
    if (Nabs > NODE_THRESHOLD) {
        o.Omega = full_turn_angle(N.x / Nabs, half_turn_of(N.y));
        if (e > CIRCULAR_THRESHOLD)
            o.omega =
                full_turn_angle(N.dot(ecc) / (Nabs * e), half_turn_of(ecc.z));
    }
    if (e > CIRCULAR_THRESHOLD)
        o.f = full_turn_angle(ecc.dot(sv.pos) / (e * sv.pos.norm()),
                              half_turn_of(sv.pos.dot(sv.vel)));
    return o;
}

/// Mean anomaly from the true anomaly @p f.
inline double mean_from_true_anomaly(double f, double e) {
    double E =
        2.0 * std::atan(std::sqrt((1.0 - e) / (1.0 + e)) * std::tan(f / 2.0));
    if (E < 0) E += 2.0 * M_PI;
    return E - e * std::sin(E);
}

/// Eccentricity vector of the orbit through @p sv.
inline Vec3 eccentricity_vector(const StateVector& sv) {
    const Vec3& r = sv.pos;
    const Vec3& v = sv.vel;
    const double vv = v.norm();
    return (r * (vv * vv - GM_SUN / r.norm()) - v * (r.dot(v))) / GM_SUN;
}

/// Energy per unit mass of the orbit through @p sv.
inline double specific_energy(const StateVector& sv) {
    const double vv = sv.vel.norm();
    return vv * vv / 2.0 - GM_SUN / sv.pos.norm();
}

// ─────────────────────────────────────────────────────────────
//  State vector → Keplerian elements  (two-body, heliocentric)
// ─────────────────────────────────────────────────────────────
inline OrbitalElements state_to_elements(const StateVector& sv) {
    const Vec3 h = sv.pos.cross(sv.vel);  // angular momentum
    const Vec3 ecc = eccentricity_vector(sv);
    const OrbitOrientation o = orientation_of(sv, h, ecc);

    OrbitalElements el;
    el.a = -GM_SUN / 2.0 / specific_energy(sv);
    el.e = ecc.norm();
    el.i = clamped_acos(h.z / h.norm());
    el.Omega = o.Omega;
    el.omega = o.omega;
    el.M0 = mean_from_true_anomaly(o.f, el.e);
    el.epoch = sv.epoch;
    return el;
}

}  // namespace orbfit

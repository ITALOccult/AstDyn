#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "planet_ephemeris.h"
#include <array>
#include <cmath>

namespace orbfit {

// Heliocentric equations of motion: Sun, planet perturbations
// (direct + indirect terms) and the 1PN correction (Soffel 2003).

/// State packed as [x, y, z, vx, vy, vz] (AU, AU/day).
using State6 = std::array<double, STATE_COMPONENTS>;

/// Force model and step control of the orbfit integrators.
struct IntegratorOptions {
    double rtol = DEFAULT_RELATIVE_TOLERANCE;
    double atol = DEFAULT_ABSOLUTE_TOLERANCE;
    double h_init = DEFAULT_INITIAL_STEP_DAY;
    double h_max = DEFAULT_MAX_STEP_DAY;
    double h_min = DEFAULT_MIN_STEP_DAY;
    bool perturbers = true;
    bool relativistic = false;
};

/// Position part of @p s.
inline Vec3 position_of(const State6& s) { return {s[0], s[1], s[2]}; }

/// Velocity part of @p s.
inline Vec3 velocity_of(const State6& s) {
    return {s[POSITION_COMPONENTS], s[POSITION_COMPONENTS + 1],
            s[POSITION_COMPONENTS + 2]};
}

/// Packed state of @p sv.
inline State6 state_of(const StateVector& sv) {
    return {sv.pos.x, sv.pos.y, sv.pos.z, sv.vel.x, sv.vel.y, sv.vel.z};
}

/// State vector holding @p y at @p epoch.
inline StateVector state_vector_of(const State6& y, double epoch) {
    StateVector sv;
    sv.epoch = epoch;
    sv.pos = position_of(y);
    sv.vel = velocity_of(y);
    return sv;
}

/// @p acc minus the direct and indirect pull of planet @p ps on @p r.
inline Vec3 with_planet_pull(Vec3 acc, const Vec3& r, const PlanetState& ps) {
    const Vec3 dp = r - ps.pos;  // target - planet
    const double dp3 = std::pow(dp.norm(), CUBE_EXPONENT);
    const double rp = ps.pos.norm();
    const double rp3 = rp * rp * rp;
    acc -= dp * (ps.gm / dp3);
    acc -= ps.pos * (ps.gm / rp3);
    return acc;
}

/// @p acc plus the perturbations of the planets Mercury ... Neptune.
inline Vec3 with_planet_perturbations(Vec3 acc, const Vec3& r, double t) {
    for (int pid = 0; pid < PERTURBING_PLANETS; pid++)
        acc = with_planet_pull(acc, r, planet_state(pid, t));
    return acc;
}

/// Radial factor of the 1PN acceleration.
inline double pn_radial_factor(double rdotv, double vv2, double rv) {
    return PN_COEFFICIENT * GM_SUN / rv - vv2 +
           PN_COEFFICIENT * rdotv * rdotv / rv / rv *
               PN_RADIAL_VELOCITY_FACTOR;
}

/// 1PN acceleration of the Sun at @p r moving with @p v.
inline Vec3 relativistic_correction(const Vec3& r, const Vec3& v, double rv,
                                    double rv3) {
    const double rdotv = r.dot(v);
    const double c2 = CLIGHT * CLIGHT;
    const Vec3 pn =
        r * (-GM_SUN / rv3) * pn_radial_factor(rdotv, v.norm2(), rv) +
        v * (PN_COEFFICIENT * rdotv / rv);
    return pn * (1.0 / c2);
}

/// Acceleration at @p r, @p v and time @p t under the force model @p opt.
inline Vec3 acceleration(const Vec3& r, const Vec3& v, double t,
                         const IntegratorOptions& opt) {
    const double rv = r.norm();
    const double rv3 = rv * rv * rv;
    Vec3 acc = r * (-GM_SUN / rv3);
    if (opt.perturbers) acc = with_planet_perturbations(acc, r, t);
    if (opt.relativistic) acc += relativistic_correction(r, v, rv, rv3);
    return acc;
}

/// Time derivative of the state @p s at @p t.
inline State6 eom(const State6& s, double t, const IntegratorOptions& opt) {
    const Vec3 v = velocity_of(s);
    const Vec3 acc = acceleration(position_of(s), v, t, opt);
    return {v.x, v.y, v.z, acc.x, acc.y, acc.z};
}

}  // namespace orbfit

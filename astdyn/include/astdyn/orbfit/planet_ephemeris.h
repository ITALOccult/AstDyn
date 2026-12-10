#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "planet_mean_elements.h"
#include <cmath>

namespace orbfit {

// Planetary ephemeris from mean elements (truncated, suitable for
// NEO/asteroid work within a century of J2000).

/// Heliocentric ecliptic J2000 state of a planet.
struct PlanetState {
    Vec3 pos;  // AU, heliocentric ecliptic J2000
    Vec3 vel;  // AU/day
    double gm;
};

/// Element at J2000 plus its secular drift over @p centuries.
inline double secular_value(double at_j2000, double rate_per_century,
                            double centuries) {
    return at_j2000 + rate_per_century * centuries;
}

/// Secular angle in degrees converted to radians.
inline double secular_angle_rad(double at_j2000_deg, double rate_deg_cy,
                                double centuries) {
    return secular_value(at_j2000_deg, rate_deg_cy, centuries) * DEG2RAD;
}

/// Angle reduced to [0, 2 pi).
inline double normalized_angle_rad(double angle_rad) {
    double reduced_rad = std::fmod(angle_rad, 2.0 * M_PI);
    if (reduced_rad < 0) reduced_rad += 2.0 * M_PI;
    return reduced_rad;
}

/// Osculating elements of the planet @p p at @p t_jd.
inline OrbitalElements planet_elements(const PlanetKep& p, double t_jd) {
    const double T = (t_jd - JD_J2000) / DAYS_PER_CENTURY;
    const double lp = secular_angle_rad(p.lp0, p.lpdot, T);
    OrbitalElements el;
    el.a = secular_value(p.a0, p.adot, T);
    el.e = secular_value(p.e0, p.edot, T);
    el.i = secular_angle_rad(p.i0, p.idot, T);
    el.Omega = secular_angle_rad(p.Om0, p.Omdot, T);
    el.omega = lp - el.Omega;
    el.M0 = normalized_angle_rad(secular_angle_rad(p.L0, p.Ldot, T) - lp);
    el.epoch = t_jd;
    return el;
}

/// State of planet @p pid (0 = Mercury ... 8 = Pluto) at @p t_jd.
inline PlanetState planet_state(int pid, double t_jd) {
    const auto& p = PLANET_KEP[pid];
    auto sv = elements_to_state(planet_elements(p, t_jd), t_jd);
    return {sv.pos, sv.vel, p.gm};
}

}  // namespace orbfit

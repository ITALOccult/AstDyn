#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "integrator.h"
#include <vector>

namespace orbfit {

// Close approaches to a planet: daily scan of the distance, bisection
// around each local minimum below the alert distance.

/// One close approach.
struct CloseApproach {
    double t_ca;           // [JD] time of closest approach
    double distance;       // [AU]
    double v_inf;          // [km/s] relative speed at closest approach
    bool possible_impact;  // distance < 2 Earth radii
};

/// Time span of the search [JD].
struct CloseApproachWindow {
    double t_start;
    double t_end;
};

/// Planet and alert distance of the search.
struct CloseApproachOptions {
    double planet_gm = GM_EARTH + GM_MOON;  // not used by the search
    int planet_id = EARTH_PLANET_INDEX;
    double alert_dist = CLOSE_APPROACH_ALERT_AU;  // AU
    IntegratorOptions iopt;
};

/// Object, planet and integrator of a search.
struct EncounterGeometry {
    StateVector sv;
    int planet_id;
    double alert_dist;
    IntegratorOptions iopt;
};

/// Time bracket of the bisection.
struct TimeBracket {
    double ta, tb;
};

/// Object-planet distance at @p t [AU].
inline double distance_at(const EncounterGeometry& g, double t) {
    const auto sv_t = propagate(g.sv, t, g.iopt);
    const auto pl = planet_state(g.planet_id, t);
    return (sv_t.pos - pl.pos).norm();
}

/// @p b halved towards the smaller distance, unchanged when the middle
/// is the closest point.
inline TimeBracket narrowed(const EncounterGeometry& g, TimeBracket b) {
    const double tm = (b.ta + b.tb) / 2;
    const double da = distance_at(g, b.ta), db = distance_at(g, b.tb);
    const double dm = distance_at(g, tm);
    if (dm < da && dm < db) return b;
    if (da < db) b.tb = tm;
    if (!(da < db)) b.ta = tm;
    return b;
}

/// Time of the minimum within one scan step before @p t.
inline double refine_minimum(const EncounterGeometry& g, double t) {
    TimeBracket b{t - 2 * CLOSE_APPROACH_SCAN_STEP_DAY, t};
    for (int ref = 0; ref < CLOSE_APPROACH_REFINEMENTS; ref++) {
        b = narrowed(g, b);
        if (b.tb - b.ta < CLOSE_APPROACH_TIME_TOLERANCE_DAY) break;
    }
    return (b.ta + b.tb) / 2;
}

/// Close approach at @p t_ca.
inline CloseApproach encounter_at(const EncounterGeometry& g, double t_ca) {
    const auto sv_ca = propagate(g.sv, t_ca, g.iopt);
    const auto pl_ca = planet_state(g.planet_id, t_ca);
    const double d_ca = (sv_ca.pos - pl_ca.pos).norm();
    const Vec3 dv = sv_ca.vel - pl_ca.vel;
    const double vinf_km_s = dv.norm() * AU_KM / SECONDS_PER_DAY;
    return {t_ca, d_ca, vinf_km_s, d_ca < EARTH_RADIUS * 2.0};
}

/// Close approaches of @p g within @p window.
inline std::vector<CloseApproach> scan_close_approaches(
    const EncounterGeometry& g, const CloseApproachWindow& window) {
    std::vector<CloseApproach> results;
    double d_prev = CLOSE_APPROACH_START_AU;
    for (double t = window.t_start; t <= window.t_end;
         t += CLOSE_APPROACH_SCAN_STEP_DAY) {
        const double d = distance_at(g, t);
        if (d < g.alert_dist && !(d < d_prev))
            results.push_back(encounter_at(g, refine_minimum(g, t)));
        d_prev = d;
    }
    return results;
}

/// Close approaches of the orbit @p el to a planet within @p window.
inline std::vector<CloseApproach> find_close_approaches(
    const OrbitalElements& el, const CloseApproachWindow& window,
    const CloseApproachOptions& opt = CloseApproachOptions{}) {
    return scan_close_approaches({elements_to_state(el, el.epoch),
                                  opt.planet_id, opt.alert_dist, opt.iopt},
                                 window);
}

}  // namespace orbfit

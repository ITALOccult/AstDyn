#pragma once
// planet_cache.h — must be included BEFORE integrator.h or after overriding
// planet_state Patches orbfit::planet_state with a simple time-indexed cache
// (LRU-1 per planet)

#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "../core/ProcessWide.hpp"
#include <array>
#include <cmath>

namespace orbfit {

// Override planet_state with a simple last-value cache per planet
// The RK45 stepper calls planet_state with the same or nearby t many times.
// This gives ~6-8x speedup.

struct CachedPlanetState {
    double t_cached = CACHE_EMPTY_EPOCH;
    PlanetState state{};
};

inline PlanetState planet_state_cached(int pid, double t) {
    // Per-planet cache (thread-unsafe, fine for single-threaded use)
    using Cache = std::array<CachedPlanetState, PLANET_COUNT>;
    auto& c = astdyn::core::process_wide<Cache>()[pid];
    if (std::abs(c.t_cached - t) < CACHE_EPOCH_TOLERANCE) return c.state;
    c.state = planet_state(pid, t);
    c.t_cached = t;
    return c.state;
}

/// Which planets pull the body in eom_fast().
enum class PlanetPerturbations { NONE, ALL };

/// Adds to @p acc the pull of planet @p pid on a body at @p r, relative to
/// the Sun.
inline void add_planet_pull(Vec3& acc, const Vec3& r, int pid, double t) {
    auto ps = planet_state_cached(pid, t);
    Vec3 dp = r - ps.pos;
    acc -= dp * (ps.gm / std::pow(dp.norm(), CUBE_EXPONENT));
    acc -= ps.pos * (ps.gm / std::pow(ps.pos.norm(), CUBE_EXPONENT));
}

/// Equations of motion with the cached planet positions, faster than eom().
inline State6 eom_fast(
    const State6& s, double t,
    PlanetPerturbations perturbations = PlanetPerturbations::ALL) {
    const Vec3 r{s[0], s[1], s[2]};
    const double distance = r.norm();
    Vec3 acc = r * (-GM_SUN / (distance * distance * distance));
    if (perturbations == PlanetPerturbations::ALL)
        for (int pid = 0; pid < PERTURBING_PLANETS; pid++)
            add_planet_pull(acc, r, pid, t);
    return {s[POSITION_COMPONENTS],
            s[POSITION_COMPONENTS + 1],
            s[POSITION_COMPONENTS + 2],
            acc.x,
            acc.y,
            acc.z};
}

/// Equations of motion with or without the planets; the second flag never
/// had any effect.
[[deprecated(
    "use eom_fast(s, t, PlanetPerturbations); will be removed by 2027-03-01")]]
// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
inline State6 eom_fast(const State6& s, double t, bool perturbers,
                       bool = false) {
    return eom_fast(
        s, t,
        perturbers ? PlanetPerturbations::ALL : PlanetPerturbations::NONE);
}

}  // namespace orbfit

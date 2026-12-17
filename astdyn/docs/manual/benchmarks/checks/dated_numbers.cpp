// Numbers of Chapters 2, 5 and 6 that were measured on 2026-12-05,
// measured again on the current library:
//   tdb  : TDB-TT (s) every day over MJD 40000-70000 (compared with ERFA by
//          dated_numbers_erfa.py)
//   tai  : TAI-UTC (s) on the 1961-1971 dates of the USNO table
//   kepler: largest number of Newton steps of solve_kepler_elliptic over
//          36000 mean anomalies, tolerance 1e-12, for e = .01 .1 .3 .6 .9
//   roundtrip: Delta a of the Chapter 5 example
#include <astdyn/core/physics_state.hpp>
#include <astdyn/core/frame_tags.hpp>
#include <astdyn/math/kepler_solver.hpp>
#include <astdyn/propagation/OrbitalElements.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <astdyn/time/epoch.hpp>
#include <cmath>
#include <cstdio>
#include <cstring>

using namespace astdyn;

static int newton_steps(double M, double e) {
    math::KeplerBracket bracket{0.0, constants::TWO_PI};
    double E = math::danby_start(M, e, bracket);
    for (int n = 1; n <= 200; ++n) {
        const double next = math::bracketed_newton(E, M, e, bracket);
        if (std::abs(next - E) < 1e-12 || bracket.hi - bracket.lo < 1e-12)
            return n;
        E = next;
    }
    return -1;
}

int main(int argc, char** argv) {
    const char* what = argc > 1 ? argv[1] : "";
    if (!std::strcmp(what, "tdb"))
        for (int mjd = 40000; mjd <= 70000; ++mjd)
            std::printf("%d %.12e\n", mjd,
                        (time::tt_to_tdb(mjd) - mjd) * 86400.0);
    if (!std::strcmp(what, "tai"))
        for (double mjd = 37300.0; mjd < 41317.0; mjd += 0.5)
            std::printf("%.1f %.15f\n", mjd, time::tai_minus_utc_seconds(mjd));
    if (!std::strcmp(what, "kepler"))
        for (double e : {0.01, 0.1, 0.3, 0.6, 0.9}) {
            int worst = 0, worst_k = 0, over10 = 0;
            for (int k = 0; k < 36000; ++k) {
                const int n = newton_steps(k * constants::TWO_PI / 36000, e);
                if (n > 10) ++over10;
                if (k > 0 && n > worst) { worst = n; worst_k = k; }
            }
            std::printf("e %.2f M=0: %d steps; other M: max %d (M = %.2f deg),"
                        " %d of 36000 above 10\n", e,
                        newton_steps(0.0, e), worst, worst_k / 100.0, over10);
        }
    if (!std::strcmp(what, "roundtrip")) {
        using namespace astdyn::physics;
        using namespace astdyn::time;
        auto epoch = EpochTDB::from_jd(2460000.0);
        auto kep = KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
            epoch, {2.77, 0.078, 10.6, 80.3, 73.1, 15.2});
        auto sv = propagation::keplerian_to_cartesian(kep);
        auto kep2 = propagation::cartesian_to_keplerian<core::ECLIPJ2000>(sv);
        std::printf("Delta a: %g AU\n", (kep2.a - kep.a).to_au());
        std::printf("Period: %.6f days\n", kep.period_days());
    }
}

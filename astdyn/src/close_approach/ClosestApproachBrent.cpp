#include "ClosestApproachBrent.hpp"

#include <algorithm>
#include <cmath>

#include "ClosestApproachConstants.hpp"

namespace astdyn::close_approach::closest {

namespace {

/// Ends of the bracket and the values of f there.
struct BrentBracket {
    double ja, fa, jb, fb;
};

/// Bracket, contrapoint c and the last two steps d and e.
struct BrentState : BrentBracket {
    double c, fc;
    double d, e;
};

// The contrapoint is the end where f has the other sign, and jb the end
// with the smaller |f|.
void arrange_bracket(BrentState& st) {
    if (st.fb * st.fc > 0.0) {
        st.c = st.ja;
        st.fc = st.fa;
        st.d = st.e = st.jb - st.ja;
    }
    if (std::abs(st.fc) < std::abs(st.fb)) {
        st.ja = st.jb;
        st.fa = st.fb;
        st.jb = st.c;
        st.fb = st.fc;
        st.c = st.ja;
        st.fc = st.fa;
    }
}

/// Secant (ja == c) or inverse quadratic interpolation: p / q.
std::pair<double, double> interpolation(const BrentState& st, double xm) {
    double s = st.fb / st.fa;
    if (st.ja == st.c) return {2.0 * xm * s, 1.0 - s};
    double r = st.fb / st.fc;
    double q = st.fa / st.fc;
    s = st.fb / st.fa;
    double p = s * (2.0 * xm * q * (q - r) - (st.jb - st.ja) * (r - 1.0));
    return {p, (q - 1.0) * (r - 1.0) * (s - 1.0)};
}

// Interpolation when it stays inside the bracket and shrinks fast enough,
// bisection otherwise.
void choose_step(BrentState& st, double xm, double tol1) {
    if (!(std::abs(st.e) >= tol1 && std::abs(st.fa) > std::abs(st.fb))) {
        st.d = xm;
        st.e = st.d;
        return;
    }
    auto [p, q] = interpolation(st, xm);
    if (p > 0.0)
        q = -q;
    else
        p = -p;
    if (2.0 * p <
        std::min(BRENT_INTERPOLATION_LIMIT * xm * q - std::abs(tol1 * q),
                 std::abs(st.e * q))) {
        st.e = st.d;
        st.d = p / q;
    } else {
        st.d = xm;
        st.e = st.d;
    }
}

}  // namespace

double brent_root(const std::function<double(double)>& f, Bracket bracket,
                  double tol) {
    BrentState st{bracket.ja,
                  bracket.fa,
                  bracket.jb,
                  bracket.fb,
                  bracket.ja,
                  bracket.fa,
                  bracket.jb - bracket.ja,
                  0.0};
    st.e = st.d;
    for (int i = 0; i < BRENT_MAX_ITERATIONS; ++i) {
        arrange_bracket(st);
        double tol1 = 2.0 * BRENT_EPSILON * std::abs(st.jb) + BRENT_HALF * tol;
        double xm = BRENT_HALF * (st.c - st.jb);
        if (std::abs(xm) <= tol1 || st.fb == 0.0) return st.jb;
        choose_step(st, xm, tol1);
        st.ja = st.jb;
        st.fa = st.fb;
        st.jb += (std::abs(st.d) > tol1) ? st.d : (xm > 0 ? tol1 : -tol1);
        st.fb = f(st.jb);
    }
    return st.jb;
}

}  // namespace astdyn::close_approach::closest

#pragma once
#include "constants.h"
#include <array>
#include <cmath>
#include <cstddef>

namespace orbfit {

// Building blocks shared by the fixed-step RK4 and the adaptive
// Dormand-Prince integrators, for any packed state std::array<double, N>.

/// Component-wise a + b * scale.
template <std::size_t N>
std::array<double, N> axpy(const std::array<double, N>& a,
                           const std::array<double, N>& b, double scale) {
    std::array<double, N> r;
    for (std::size_t i = 0; i < N; i++) r[i] = a[i] + b[i] * scale;
    return r;
}

/// The four RK4 slopes.
template <class State>
struct Rk4Stages {
    State k1, k2, k3, k4;
};

/// RK4 slopes of @p derivative(state, t) from @p y at @p t with step @p h.
template <class State, class Derivative>
Rk4Stages<State> rk4_stages(const State& y, double t, double h,
                            const Derivative& derivative) {
    Rk4Stages<State> k;
    k.k1 = derivative(y, t);
    k.k2 = derivative(axpy(y, k.k1, h / 2), t + h / 2);
    k.k3 = derivative(axpy(y, k.k2, h / 2), t + h / 2);
    k.k4 = derivative(axpy(y, k.k3, h), t + h);
    return k;
}

/// State after one RK4 step of size @p h with slopes @p k.
template <class State>
State rk4_advance(const State& y, const Rk4Stages<State>& k, double h) {
    State yn;
    for (std::size_t i = 0; i < y.size(); i++)
        yn[i] = y[i] + h / RK4_DENOMINATOR *
                           (k.k1[i] + 2 * k.k2[i] + 2 * k.k3[i] + k.k4[i]);
    return yn;
}

/// State, time and next step of a running integration.
template <class State>
struct IntegrationCursor {
    State y;
    double t;
    double h;
};

/// +1 when integrating forward to @p t_end, -1 otherwise.
inline double integration_direction(double t_start, double t_end) {
    return (t_end > t_start) ? 1.0 : -1.0;
}

/// @p c with its step shortened so as not to overshoot @p t_end.
template <class State>
IntegrationCursor<State> clipped(IntegrationCursor<State> c, double t_end) {
    if (std::abs(c.h) > std::abs(t_end - c.t)) c.h = t_end - c.t;
    return c;
}

}  // namespace orbfit

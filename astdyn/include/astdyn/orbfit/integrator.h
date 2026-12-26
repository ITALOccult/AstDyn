#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "planet_ephemeris.h"
#include "equations_of_motion.h"
#include "runge_kutta.h"
#include "dormand_prince.h"
#include "state_transition.h"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <utility>

namespace orbfit {

/// One fixed RK4 step of size @p h from @p y at @p t.
inline State6 rk4_step(const State6& y, double t, double h,
                       const IntegratorOptions& opt = IntegratorOptions{}) {
    const auto derivative = [&opt](const State6& s, double tt) {
        return eom(s, tt, opt);
    };
    return rk4_advance(y, rk4_stages(y, t, h, derivative), h);
}

/// Sum of state * coefficient over @p terms, accumulated in order.
inline State6 linear_combination(
    std::initializer_list<std::pair<const State6*, double>> terms) {
    State6 r{};
    r.fill(0.0);
    for (auto& [v, c] : terms)
        for (int i = 0; i < STATE_COMPONENTS; i++) r[i] += (*v)[i] * c;
    return r;
}

/// The seven Dormand-Prince slopes of one attempted step.
struct DpStages {
    State6 k1, k2, k3, k4, k5, k6, k7;
};

/// Slopes k1 ... k4 of the step @p h from @p y at @p t.
inline DpStages dp_first_stages(const State6& y, double t, double h,
                                const IntegratorOptions& opt) {
    DpStages k;
    k.k1 = eom(y, t, opt);
    k.k2 = eom(axpy(y, k.k1, h * DP_A21), t + h * DP_C2, opt);
    k.k3 = eom(linear_combination(
                   {{&y, 1}, {&k.k1, h * DP_A31}, {&k.k2, h * DP_A32}}),
               t + h * DP_C3, opt);
    k.k4 = eom(linear_combination({{&y, 1},
                                   {&k.k1, h * DP_A41},
                                   {&k.k2, h * DP_A42},
                                   {&k.k3, h * DP_A43}}),
               t + h * DP_C4, opt);
    return k;
}

/// Fifth-order solution from @p y with slopes @p k and step @p h.
inline State6 dp_solution(const State6& y, const DpStages& k, double h) {
    State6 y5;
    for (int i = 0; i < STATE_COMPONENTS; i++)
        y5[i] = y[i] + h * (DP_B1 * k.k1[i] + DP_B3 * k.k3[i] +
                            DP_B4 * k.k4[i] + DP_B5 * k.k5[i] +
                            DP_B6 * k.k6[i]);
    return y5;
}

/// One attempted Dormand-Prince step: start, slopes, solution, size.
struct DpStep {
    State6 y;
    State6 y5;
    DpStages k;
    double h;
};

/// @p step with the slopes k5, k6 of its step from time @p t.
inline DpStep dp_last_stages(DpStep step, double t,
                             const IntegratorOptions& opt) {
    const State6& y = step.y;
    DpStages& k = step.k;
    const double h = step.h;
    k.k5 = eom(linear_combination({{&y, 1}, {&k.k1, h * DP_A51},
                                   {&k.k2, h * DP_A52}, {&k.k3, h * DP_A53},
                                   {&k.k4, h * DP_A54}}),
               t + h, opt);
    k.k6 = eom(linear_combination({{&y, 1}, {&k.k1, h * DP_A61},
                                   {&k.k2, h * DP_A62}, {&k.k3, h * DP_A63},
                                   {&k.k4, h * DP_A64}, {&k.k5, h * DP_A65}}),
               t + h, opt);
    return step;
}

/// Attempted step of size @p h from @p y at @p t.
inline DpStep dp_step(const State6& y, double t, double h,
                      const IntegratorOptions& opt) {
    DpStep step = dp_last_stages({y, {}, dp_first_stages(y, t, h, opt), h},
                                 t, opt);
    step.y5 = dp_solution(y, step.k, h);
    step.k.k7 = eom(step.y5, t + h, opt);
    return step;
}

/// Difference of the fifth- and fourth-order solutions, component @p i.
inline double dp_error_estimate(const DpStages& k, int i, double h) {
    return h * (DP_E1 * k.k1[i] + DP_E3 * k.k3[i] + DP_E4 * k.k4[i] +
                DP_E5 * k.k5[i] + DP_E6 * k.k6[i] + DP_E7 * k.k7[i]);
}

/// RMS of the error estimate scaled by atol + rtol |y| (accept when <= 1).
inline double dp_error_norm(const DpStep& step, const IntegratorOptions& opt) {
    double err = 0.0;
    for (int i = 0; i < STATE_COMPONENTS; i++) {
        const double ei = dp_error_estimate(step.k, i, step.h);
        const double sc =
            opt.atol + opt.rtol * std::max(std::abs(step.y[i]),
                                           std::abs(step.y5[i]));
        err += (ei / sc) * (ei / sc);
    }
    return std::sqrt(err / STATE_COMPONENTS);
}

/// Smallest and largest step size [day].
struct StepBounds {
    double h_min;
    double h_max;
};

/// Dormand-Prince controller: step after a step @p h with scaled error
/// @p err, within @p bounds, in the direction @p sign.
inline double dp_next_step(double h, double err, double sign,
                           StepBounds bounds) {
    double factor = DP_SAFETY * std::pow(1.0 / (err + DP_ERROR_FLOOR),
                                         DP_EXPONENT);
    factor = std::max(DP_MIN_FACTOR, std::min(factor, DP_MAX_FACTOR));
    h *= factor;
    h = std::copysign(std::min(std::abs(h), bounds.h_max), sign);
    return std::copysign(std::max(std::abs(h), bounds.h_min), sign);
}

/// Next step after a step @p h with scaled error @p err.
inline double next_step_size(double h, double err, double sign,
                             const IntegratorOptions& opt) {
    return dp_next_step(h, err, sign, {opt.h_min, opt.h_max});
}

/// @p c after one attempted step: advanced when accepted, new step size.
inline IntegrationCursor<State6> dp_attempt(IntegrationCursor<State6> c,
                                            double sign,
                                            const IntegratorOptions& opt) {
    const DpStep step = dp_step(c.y, c.t, c.h, opt);
    const double err = dp_error_norm(step, opt);
    if (err <= 1.0) {
        c.t += c.h;
        c.y = step.y5;
    }
    c.h = next_step_size(c.h, err, sign, opt);
    return c;
}

/// State of @p sv0 at @p t_end, Dormand-Prince 5(4) with adaptive step.
inline StateVector propagate(
    const StateVector& sv0, double t_end,
    const IntegratorOptions& opt = IntegratorOptions{}) {
    const double sign = integration_direction(sv0.epoch, t_end);
    IntegrationCursor<State6> c{state_of(sv0), sv0.epoch, sign * opt.h_init};
    for (int step = 0; step < DP_MAX_STEPS; step++) {
        if (sign * (t_end - c.t) <= 0.0) break;
        c = dp_attempt(clipped(c, t_end), sign, opt);
    }
    return state_vector_of(c.y, t_end);
}

}  // namespace orbfit

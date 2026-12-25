#pragma once
#include "constants.h"
#include "equations_of_motion.h"
#include "runge_kutta.h"
#include <array>

namespace orbfit {

// Variational equations: the 6x6 state transition matrix Phi satisfies
// dPhi/dt = A(t) Phi, Phi(t0) = I, with A = df/dy the Jacobian of the
// EOM, here by central finite differences.

/// State and state transition matrix (row-major).
struct StateSTM {
    State6 y;
    std::array<double, STATE_COMPONENTS * STATE_COMPONENTS> Phi;
};

/// State followed by the STM, integrated as one vector.
using AugmentedState = std::array<double, AUGMENTED_COMPONENTS>;
using Matrix6 =
    std::array<std::array<double, STATE_COMPONENTS>, STATE_COMPONENTS>;

/// Index of Phi(row, col) in an AugmentedState.
inline int phi_index(int row, int col) {
    return STATE_COMPONENTS + row * STATE_COMPONENTS + col;
}

/// @p y with component @p j moved by @p delta.
inline State6 shifted(State6 y, int j, double delta) {
    y[j] += delta;
    return y;
}

/// (f_plus - f_minus) / (2 eps), component-wise.
inline State6 central_difference(const State6& f_plus, const State6& f_minus) {
    State6 column;
    for (int i = 0; i < STATE_COMPONENTS; i++)
        column[i] = (f_plus[i] - f_minus[i]) / (2 * STM_JACOBIAN_STEP);
    return column;
}

/// Jacobian df/dy of the EOM at @p y, @p t.
inline Matrix6 eom_jacobian(const State6& y, double t,
                            const IntegratorOptions& opt) {
    Matrix6 A{};
    for (int j = 0; j < STATE_COMPONENTS; j++) {
        const State6 column = central_difference(
            eom(shifted(y, j, STM_JACOBIAN_STEP), t, opt),
            eom(shifted(y, j, -STM_JACOBIAN_STEP), t, opt));
        for (int i = 0; i < STATE_COMPONENTS; i++) A[i][j] = column[i];
    }
    return A;
}

/// Element (i, j) of A * Phi, Phi taken from @p s.
inline double a_times_phi(const Matrix6& A, const AugmentedState& s, int i,
                          int j) {
    double v = 0;
    for (int k = 0; k < STATE_COMPONENTS; k++)
        v += A[i][k] * s[phi_index(k, j)];
    return v;
}

/// The state of the body, without the transition matrix.
inline State6 body_state(const AugmentedState& s) {
    State6 y;
    for (int i = 0; i < STATE_COMPONENTS; i++) y[i] = s[i];
    return y;
}

/// Derivative of the body state in its place, zero for the matrix.
inline AugmentedState body_derivative(const State6& y, double t,
                                      const IntegratorOptions& opt) {
    AugmentedState ds{};
    const State6 dy = eom(y, t, opt);
    for (int i = 0; i < STATE_COMPONENTS; i++) ds[i] = dy[i];
    return ds;
}

/// Time derivative of the augmented state @p s at @p t.
inline AugmentedState stm_derivative(const AugmentedState& s, double t,
                                     const IntegratorOptions& opt) {
    AugmentedState ds = body_derivative(body_state(s), t, opt);
    const Matrix6 A = eom_jacobian(body_state(s), t, opt);
    for (int i = 0; i < STATE_COMPONENTS; i++)
        for (int j = 0; j < STATE_COMPONENTS; j++)
            ds[phi_index(i, j)] = a_times_phi(A, s, i, j);
    return ds;
}

/// Augmented state of @p sv with Phi = I.
inline AugmentedState with_identity_stm(const StateVector& sv) {
    AugmentedState s{};
    const State6 y = state_of(sv);
    for (int i = 0; i < STATE_COMPONENTS; i++) s[i] = y[i];
    for (int i = 0; i < STATE_COMPONENTS; i++) s[phi_index(i, i)] = 1.0;
    return s;
}

/// State and STM held in @p s.
inline StateSTM split_augmented(const AugmentedState& s) {
    StateSTM out;
    for (int i = 0; i < STATE_COMPONENTS; i++) out.y[i] = s[i];
    for (std::size_t i = 0; i < out.Phi.size(); i++)
        out.Phi[i] = s[STATE_COMPONENTS + i];
    return out;
}

/// State and STM from @p sv0 to @p t_end with fixed-step RK4 (h_init).
inline StateSTM propagate_stm(
    const StateVector& sv0, double t_end,
    const IntegratorOptions& opt = IntegratorOptions{}) {
    const double sign = integration_direction(sv0.epoch, t_end);
    IntegrationCursor<AugmentedState> c{with_identity_stm(sv0), sv0.epoch,
                                        sign * opt.h_init};
    const auto derivative = [&opt](const AugmentedState& s, double t) {
        return stm_derivative(s, t, opt);
    };
    for (int step = 0; step < STM_MAX_STEPS && sign * (t_end - c.t) > 0;
         step++) {
        c = clipped(c, t_end);
        c.y = rk4_advance(c.y, rk4_stages(c.y, c.t, c.h, derivative), c.h);
        c.t += c.h;
    }
    return split_augmented(c.y);
}

}  // namespace orbfit

#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "observations.h"
#include <cmath>
#include <optional>
#include <vector>

namespace orbfit {

// Linearized least-squares problem of the differential corrections:
// residuals xi, weights w, design matrix H (2 rows per observation),
// normal equations (H^T W H) dx = H^T W xi.

/// Residuals and partials of one observation.
struct ObservationFit {
    double dra;
    double ddec;
    Matrix partials;  // 2×6
};

/// Residuals of @p o and their partials with respect to the elements.
inline ObservationFit linearize(const OrbitalElements& el,
                                const Observation& o,
                                const IntegratorOptions& iopt) {
    auto [dra, ddec] = residual(el, o, iopt);
    return {dra, ddec, obs_partials(el, o, iopt)};
}

/// Weighted squared residual of @p o.
inline double chi2_term(const ObservationFit& f, const Observation& o) {
    return f.dra * f.dra * o.w_ra() + f.ddec * f.ddec * o.w_dec();
}

/// Design matrix, residuals, weights and chi2 of all observations.
struct DesignSystem {
    Matrix H;
    std::vector<double> xi;
    std::vector<double> w;
    double chi2 = 0.0;
};

/// @p sys with the two rows of observation @p k (fit @p f) filled in.
inline void store_rows(DesignSystem& sys, int k, const ObservationFit& f,
                       const Observation& o) {
    sys.xi[2 * k] = f.dra;
    sys.xi[2 * k + 1] = f.ddec;
    sys.w[2 * k] = o.w_ra();
    sys.w[2 * k + 1] = o.w_dec();
    sys.chi2 += chi2_term(f, o);
    for (int j = 0; j < ELEMENT_COUNT; j++) {
        sys.H(2 * k, j) = f.partials(0, j);
        sys.H(2 * k + 1, j) = f.partials(1, j);
    }
}

/// Linearized problem of @p obs around @p el.
inline DesignSystem build_design(const OrbitalElements& el,
                                 const std::vector<Observation>& obs,
                                 const IntegratorOptions& iopt) {
    const int m = 2 * static_cast<int>(obs.size());
    DesignSystem sys{Matrix(m, ELEMENT_COUNT, 0.0),
                     std::vector<double>(m, 0.0),
                     std::vector<double>(m, 0.0)};
    for (int k = 0; k < static_cast<int>(obs.size()); k++)
        store_rows(sys, k, linearize(el, obs[k], iopt), obs[k]);
    return sys;
}

/// Sum over rows k of H(k, i) w_k v_k.
template <class Column>
double weighted_dot(const DesignSystem& sys, int i, const Column& v) {
    double s = 0;
    for (int k = 0; k < sys.H.rows; k++) s += sys.H(k, i) * sys.w[k] * v(k);
    return s;
}

/// Normal matrix H^T W H and right-hand side H^T W xi.
struct NormalSystem {
    Matrix C;
    std::vector<double> b;
};

/// Normal equations of @p sys.
inline NormalSystem normal_equations(const DesignSystem& sys) {
    NormalSystem ns{Matrix(ELEMENT_COUNT, ELEMENT_COUNT, 0.0),
                    std::vector<double>(ELEMENT_COUNT, 0.0)};
    for (int i = 0; i < ELEMENT_COUNT; i++) {
        for (int j = 0; j < ELEMENT_COUNT; j++)
            ns.C(i, j) = weighted_dot(sys, i,
                                      [&](int k) { return sys.H(k, j); });
        ns.b[i] = weighted_dot(sys, i, [&](int k) { return sys.xi[k]; });
    }
    return ns;
}

/// Correction dx of the normal equations, Levenberg-Marquardt damped by
/// @p lambda when given, or nothing when the system is singular.
inline std::optional<std::vector<double>> solve_correction(
    const NormalSystem& ns, std::optional<double> lambda) {
    Matrix Clm = ns.C;
    if (lambda)
        for (int i = 0; i < ELEMENT_COUNT; i++)
            Clm(i, i) += *lambda * ns.C(i, i);
    try {
        return solve_linear(Clm, ns.b);
    } catch (...) {
        return std::nullopt;
    }
}

}  // namespace orbfit

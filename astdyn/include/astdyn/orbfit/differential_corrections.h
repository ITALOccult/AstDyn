#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "element_partials.h"
#include "observations.h"
#include "fit_result.h"
#include "normal_equations.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <vector>

namespace orbfit {

// Differential corrections (Gauss-Newton + Levenberg-Marquardt).
// Minimises chi2 = sum [(dRA/sigma_RA)^2 + (dDec/sigma_Dec)^2] over the
// elements (a, e, i, Omega, omega, M0).

/// Differential corrections options.
struct DCOptions {
    int max_iter = DC_MAX_ITERATIONS;
    double conv_rms = DC_CONVERGENCE_RMS_ARCSEC;  // RMS change [arcsec]
    double conv_delta = DC_CONVERGENCE_STEP;      // element change norm
    double lambda_init = DC_LAMBDA_INITIAL;  // Levenberg-Marquardt damping
    bool use_lm = true;  // Levenberg-Marquardt (robust) vs pure GN
    bool verbose = false;
    IntegratorOptions iopt;
};

/// Progress of the iterations.
struct DcState {
    OrbitalElements el;
    double rms_prev;
    double lambda;
    double rms = 0.0;
    int iter = 0;
    bool converged = false;
};

enum class DcNext { iterate, stop };

/// @p el moved by the correction @p dx.
inline OrbitalElements corrected(const OrbitalElements& el,
                                 const std::vector<double>& dx) {
    auto p = element_array(el);
    for (int k = 0; k < ELEMENT_COUNT; k++) p[k] += dx[k];
    return with_elements(p, el);
}

/// Euclidean norm of the correction @p dx.
inline double step_norm(const std::vector<double>& dx) {
    double dnorm = 0;
    for (int i = 0; i < ELEMENT_COUNT; i++) dnorm += dx[i] * dx[i];
    return std::sqrt(dnorm);
}

/// Bound elliptic orbit with a plausible semi-major axis.
inline bool is_plausible(const OrbitalElements& el) {
    const bool is_bad_axis =
        el.a < DC_MIN_SEMIMAJOR_AXIS_AU || el.a > DC_MAX_SEMIMAJOR_AXIS_AU;
    const bool is_bad_eccentricity = el.e < 0.0 || el.e >= 1.0;
    return !is_bad_axis && !is_bad_eccentricity;
}

/// Takes @p el_new unless Levenberg-Marquardt rejects it (higher RMS);
/// adapts the damping. Returns whether the step was taken.
inline bool accept_step(DcState& st, const OrbitalElements& el_new,
                        double rms_new, const DCOptions& dco) {
    const bool is_better = !dco.use_lm || rms_new < st.rms;
    if (dco.use_lm && is_better)
        st.lambda = std::max(st.lambda / DC_LAMBDA_ADAPT_FACTOR,
                             DC_LAMBDA_MIN);
    if (dco.use_lm && !is_better)
        st.lambda = std::min(st.lambda * DC_LAMBDA_ADAPT_FACTOR,
                             DC_LAMBDA_MAX);
    if (is_better) st.el = el_new;
    return is_better;
}

/// Stops when both the RMS change and the step are below the thresholds.
inline DcNext check_convergence(DcState& st, double rms_new, double dnorm,
                                const DCOptions& dco) {
    const double drms = std::abs(st.rms_prev - rms_new);
    if (drms < dco.conv_rms && dnorm < dco.conv_delta) {
        st.converged = true;
        if (dco.verbose)
            std::cout << "  Converged at iter " << st.iter + 1 << "\n";
        return DcNext::stop;
    }
    st.rms_prev = rms_new;
    return DcNext::iterate;
}

/// Applies the correction @p dx when plausible and accepted.
inline DcNext apply_correction(DcState& st, const std::vector<double>& dx,
                               const std::vector<Observation>& obs,
                               const DCOptions& dco) {
    const OrbitalElements el_new = corrected(st.el, dx);
    if (!is_plausible(el_new)) {
        st.lambda *= DC_LAMBDA_REJECT_FACTOR;
        return DcNext::iterate;
    }
    const double rms_new = compute_rms(el_new, obs, dco.iopt);
    if (!accept_step(st, el_new, rms_new, dco)) return DcNext::iterate;
    return check_convergence(st, rms_new, step_norm(dx), dco);
}

/// Damping of the normal equations: lambda with Levenberg-Marquardt.
inline std::optional<double> damping_of(const DcState& st,
                                        const DCOptions& dco) {
    if (dco.use_lm) return st.lambda;
    return std::nullopt;
}

/// One Gauss-Newton / Levenberg-Marquardt iteration.
inline DcNext dc_iteration(DcState& st, const std::vector<Observation>& obs,
                           const DCOptions& dco) {
    const DesignSystem sys = build_design(st.el, obs, dco.iopt);
    st.rms = std::sqrt(sys.chi2 / sys.H.rows);
    if (dco.verbose)
        std::cout << "  iter " << st.iter
                  << "  rms=" << std::setprecision(DC_VERBOSE_PRECISION)
                  << st.rms << " arcsec\n";
    const auto dx =
        solve_correction(normal_equations(sys), damping_of(st, dco));
    if (dx) return apply_correction(st, *dx, obs, dco);
    if (!dco.use_lm) return DcNext::stop;
    st.lambda *= DC_LAMBDA_REJECT_FACTOR;
    return DcNext::iterate;
}

/// @p C plus the normal-matrix contribution of one observation.
inline void accumulate_normal(Matrix& C, const Matrix& Hk,
                              const Observation& o) {
    for (int i = 0; i < ELEMENT_COUNT; i++)
        for (int j = 0; j < ELEMENT_COUNT; j++)
            C(i, j) += Hk(0, i) * o.w_ra() * Hk(0, j) +
                       Hk(1, i) * o.w_dec() * Hk(1, j);
}

/// Inverse of @p C, or a zero matrix when @p C is singular.
inline Matrix covariance_of(const Matrix& C) {
    try {
        return invert(C);
    } catch (...) {
        return Matrix(ELEMENT_COUNT, ELEMENT_COUNT, 0.0);
    }
}

/// Fit statistics, normal matrix and covariance at the solution of @p st.
inline FitResult final_fit(const DcState& st,
                           const std::vector<Observation>& obs,
                           const IntegratorOptions& iopt) {
    FitResult res{st.el, Matrix(), Matrix(ELEMENT_COUNT, ELEMENT_COUNT, 0.0),
                  0.0, 0.0, static_cast<int>(obs.size()), st.iter,
                  st.converged};
    for (const auto& o : obs) {
        const ObservationFit f = linearize(st.el, o, iopt);
        res.chi2 += chi2_term(f, o);
        accumulate_normal(res.normal, f.partials, o);
    }
    res.covariance = covariance_of(res.normal);
    res.rms = std::sqrt(res.chi2 / (2 * res.n_obs));
    return res;
}

/// Least-squares orbit from @p el0 and the observations @p obs.
inline FitResult differential_corrections(OrbitalElements el0,
                                          const std::vector<Observation>& obs,
                                          const DCOptions& dco = DCOptions{}) {
    if (static_cast<int>(obs.size()) < DC_MIN_OBSERVATIONS)
        throw std::runtime_error("Need at least 3 observations");
    DcState st{el0, DC_RMS_START, dco.lambda_init};
    for (st.iter = 0; st.iter < dco.max_iter; st.iter++)
        if (dc_iteration(st, obs, dco) == DcNext::stop) break;
    return final_fit(st, obs, dco.iopt);
}

}  // namespace orbfit

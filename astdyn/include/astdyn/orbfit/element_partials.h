#pragma once
// Finite-difference partial derivatives with respect to the six Keplerian
// elements, shared by the state Jacobian and the observation partials.
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace orbfit {

/// The six elements (a, e, i, Omega, omega, M0) as an array.
inline std::array<double, ELEMENT_COUNT> element_array(
    const OrbitalElements& e) {
    return {e.a, e.e, e.i, e.Omega, e.omega, e.M0};
}

/// @p base with the six elements replaced by @p p.
inline OrbitalElements with_elements(
    const std::array<double, ELEMENT_COUNT>& p, OrbitalElements base) {
    const auto& [a, e, i, Omega, omega, M0] = p;
    base.a = a;
    base.e = e;
    base.i = i;
    base.Omega = Omega;
    base.omega = omega;
    base.M0 = M0;
    return base;
}

/// Central finite-difference pair for element @p j of @p p0.
struct ElementPerturbation {
    std::array<double, ELEMENT_COUNT> plus;
    std::array<double, ELEMENT_COUNT> minus;
    double width = 0.0;  ///< plus[j] - minus[j]
};

inline ElementPerturbation perturb_element(
    const std::array<double, ELEMENT_COUNT>& p0, int j) {
    const double step = JACOBIAN_RELATIVE_STEP *
                        std::max(std::abs(p0[j]), JACOBIAN_MIN_SCALE);
    ElementPerturbation d{p0, p0};
    d.plus[j] += step;
    d.minus[j] -= step;
    d.width = d.plus[j] - d.minus[j];
    return d;
}

// ─────────────────────────────────────────────────────────────
//  Partial derivatives  ∂(r,v)/∂(a,e,i,Ω,ω,M0)  — 6×6 Jacobian
//  Computed by central finite differences (step: 1e-6 relative)
// ─────────────────────────────────────────────────────────────
inline Matrix elements_jacobian(const OrbitalElements& el, double t) {
    Matrix J(ELEMENT_COUNT, ELEMENT_COUNT);
    const auto p0 = element_array(el);
    for (int j = 0; j < ELEMENT_COUNT; j++) {
        const ElementPerturbation d = perturb_element(p0, j);
        const double h2 = d.width;
        auto svp = elements_to_state(with_elements(d.plus, el), t);
        auto svm = elements_to_state(with_elements(d.minus, el), t);
        for (int k = 0; k < POSITION_COMPONENTS; k++) {
            J(k, j) = (svp.pos[k] - svm.pos[k]) / h2;
            J(k + POSITION_COMPONENTS, j) = (svp.vel[k] - svm.vel[k]) / h2;
        }
    }
    return J;
}

}  // namespace orbfit

#pragma once
// Finite-difference partial derivatives with respect to the six Keplerian
// elements, shared by the state Jacobian and the observation partials.
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "astdyn/core/MemberPointer.hpp"
#include <algorithm>
#include <array>
#include <cmath>

namespace orbfit {

/// The six elements (a, e, i, Omega, omega, M0) as an array.
inline std::array<double, ELEMENT_COUNT> element_array(
    const OrbitalElements& e) {
    return {e.a, e.e, e.i, e.Omega, e.omega, e.M0};
}

/// The members of OrbitalElements in the order of element_array().
inline constexpr std::array<astdyn::MemberPointer<OrbitalElements, double>,
                            ELEMENT_COUNT>
    ELEMENT_MEMBERS{&OrbitalElements::a,     &OrbitalElements::e,
                    &OrbitalElements::i,     &OrbitalElements::Omega,
                    &OrbitalElements::omega, &OrbitalElements::M0};

/// @p base with the six elements replaced by @p p.
inline OrbitalElements with_elements(
    const std::array<double, ELEMENT_COUNT>& p, OrbitalElements base) {
    for (int j = 0; j < ELEMENT_COUNT; j++) base.*ELEMENT_MEMBERS[j] = p[j];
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

/// The states at @p t of the orbits moved up and down along one element.
struct StatePair {
    StateVector plus;
    StateVector minus;
    double width = 0.0;  ///< difference of the element between the two
};

/// States at @p t of @p el with element @p j moved up and down.
inline StatePair perturbed_states(const OrbitalElements& el, double t, int j) {
    const ElementPerturbation d = perturb_element(element_array(el), j);
    return {elements_to_state(with_elements(d.plus, el), t),
            elements_to_state(with_elements(d.minus, el), t), d.width};
}

// ─────────────────────────────────────────────────────────────
//  Partial derivatives  ∂(r,v)/∂(a,e,i,Ω,ω,M0)  — 6×6 Jacobian
//  Computed by central finite differences (step: 1e-6 relative)
// ─────────────────────────────────────────────────────────────
inline Matrix elements_jacobian(const OrbitalElements& el, double t) {
    Matrix J(ELEMENT_COUNT, ELEMENT_COUNT);
    for (int j = 0; j < ELEMENT_COUNT; j++) {
        const StatePair s = perturbed_states(el, t, j);
        for (int k = 0; k < POSITION_COMPONENTS; k++) {
            J(k, j) = (s.plus.pos[k] - s.minus.pos[k]) / s.width;
            J(k + POSITION_COMPONENTS, j) =
                (s.plus.vel[k] - s.minus.vel[k]) / s.width;
        }
    }
    return J;
}

}  // namespace orbfit

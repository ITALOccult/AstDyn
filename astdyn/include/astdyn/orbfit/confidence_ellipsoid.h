#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "element_partials.h"
#include "jacobi_eigen.h"
#include <cmath>
#include <vector>

namespace orbfit {

/// @p nominal moved by @p s along column @p column of @p V.
inline OrbitalElements along_column(const OrbitalElements& nominal,
                                    const Matrix& V, int column, double s) {
    auto p = element_array(nominal);
    for (int i = 0; i < ELEMENT_COUNT; i++) p[i] += s * V(i, column);
    return with_elements(p, nominal);
}

/// Positive semi-major axis and elliptic eccentricity.
inline bool is_bound_orbit(const OrbitalElements& el) {
    return el.a > 0 && el.e >= 0 && el.e < 1.0;
}

/// Confidence ellipsoid in element space: dx^T C^-1 dx <= chi2.
struct ConfidenceEllipsoid {
    Matrix covariance;   // 6×6
    double sigma_level;  // e.g. 3.0 for 3σ

    /// @p k virtual objects evenly spaced along the Line Of Variations
    /// (eigenvector of the largest eigenvalue of C) within sigma_level;
    /// unbound orbits are left out.
    std::vector<OrbitalElements> lov_sample(
        const OrbitalElements& nominal, int k = LOV_DEFAULT_SAMPLES) const {
        const EigenSystem es = jacobi_eigen(covariance);
        const int imax = dominant_index(es.values);
        const double lov_scale =
            sigma_level * std::sqrt(es.values(imax, imax));
        std::vector<OrbitalElements> pts;
        pts.reserve(k);
        for (int j = 0; j < k; j++) {
            const OrbitalElements el = along_column(
                nominal, es.vectors, imax,
                lov_scale * (-1.0 + 2.0 * j / (k - 1)));
            if (is_bound_orbit(el)) pts.push_back(el);
        }
        return pts;
    }
};

}  // namespace orbfit

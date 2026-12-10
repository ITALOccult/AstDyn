#pragma once
#include "constants.h"
#include "linalg.h"
#include <cmath>

namespace orbfit {

// Cyclic Jacobi eigen-decomposition of a small symmetric matrix.

/// Matrix reduced towards diagonal form and the accumulated rotations.
struct EigenSystem {
    Matrix values;   // eigenvalues on the diagonal once converged
    Matrix vectors;  // eigenvectors in the columns
};

/// Plane rotation of the Jacobi method.
struct JacobiRotation {
    double t, c, s;
};

/// Pair of indices (p, q) of a Jacobi rotation, p < q.
struct RotationPlane {
    int p, q;
};

/// Frobenius norm of the strict upper triangle of @p A.
inline double off_diagonal_norm(const Matrix& A) {
    double off = 0;
    for (int i = 0; i < A.rows; i++)
        for (int j = i + 1; j < A.rows; j++) off += A(i, j) * A(i, j);
    return std::sqrt(off);
}

/// Rotation that zeroes A(p, q).
inline JacobiRotation jacobi_rotation(double App, double Aqq, double Apq) {
    const double theta = (Aqq - App) / (2 * Apq);
    const double t = std::copysign(1.0, theta) /
                     (std::abs(theta) + std::sqrt(theta * theta + 1));
    const double c = 1 / std::sqrt(t * t + 1);
    return {t, c, t * c};
}

/// Rows and columns p, q of @p A outside the 2x2 block, rotated.
inline void rotate_off_block(Matrix& A, RotationPlane pl,
                             const JacobiRotation& r) {
    for (int k = 0; k < A.rows; k++) {
        if (k == pl.p || k == pl.q) continue;
        const double Akp = A(k, pl.p), Akq = A(k, pl.q);
        A(k, pl.p) = A(pl.p, k) = r.c * Akp - r.s * Akq;
        A(k, pl.q) = A(pl.q, k) = r.s * Akp + r.c * Akq;
    }
}

/// Columns p, q of the eigenvector matrix @p V, rotated.
inline void rotate_vectors(Matrix& V, RotationPlane pl,
                           const JacobiRotation& r) {
    for (int k = 0; k < V.rows; k++) {
        const double Vkp = V(k, pl.p), Vkq = V(k, pl.q);
        V(k, pl.p) = r.c * Vkp - r.s * Vkq;
        V(k, pl.q) = r.s * Vkp + r.c * Vkq;
    }
}

/// One Jacobi rotation in the plane @p pl (skipped when A(p, q) ~ 0).
inline void rotate_plane(EigenSystem& es, RotationPlane pl) {
    Matrix& A = es.values;
    const double Apq = A(pl.p, pl.q);
    if (std::abs(Apq) < JACOBI_SKIP_THRESHOLD) return;
    const double App = A(pl.p, pl.p), Aqq = A(pl.q, pl.q);
    const JacobiRotation r = jacobi_rotation(App, Aqq, Apq);
    A(pl.p, pl.p) = App - r.t * Apq;
    A(pl.q, pl.q) = Aqq + r.t * Apq;
    A(pl.p, pl.q) = A(pl.q, pl.p) = 0;
    rotate_off_block(A, pl, r);
    rotate_vectors(es.vectors, pl, r);
}

/// One cyclic sweep over all planes.
inline void jacobi_sweep(EigenSystem& es) {
    for (int p = 0; p < es.values.rows; p++)
        for (int q = p + 1; q < es.values.rows; q++) rotate_plane(es, {p, q});
}

/// Eigen-decomposition of the symmetric matrix @p A.
inline EigenSystem jacobi_eigen(const Matrix& A) {
    EigenSystem es{A, Matrix::identity(A.rows)};
    for (int sweep = 0; sweep < JACOBI_MAX_SWEEPS; sweep++) {
        if (off_diagonal_norm(es.values) < JACOBI_OFF_DIAGONAL_TOLERANCE)
            break;
        jacobi_sweep(es);
    }
    return es;
}

/// Index of the largest diagonal element (first one on ties).
inline int dominant_index(const Matrix& A) {
    int imax = 0;
    for (int i = 1; i < A.rows; i++)
        if (A(i, i) > A(imax, imax)) imax = i;
    return imax;
}

}  // namespace orbfit

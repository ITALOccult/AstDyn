#pragma once
#include <array>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <iostream>
#include <iomanip>
#include "constants.h"

namespace orbfit {

/** @brief Three Cartesian components, reached by name or by index. */
struct Components3 {
    double x, y, z;

    Components3(double x = 0, double y = 0, double z = 0) : x(x), y(y), z(z) {}

    double dot(const Components3& o) const {
        return x * o.x + y * o.y + z * o.z;
    }
    double norm() const { return std::sqrt(x * x + y * y + z * z); }
    double norm2() const { return x * x + y * y + z * z; }

    double& operator[](int i) {
        if (i == 0) return x;
        if (i == 1) return y;
        return z;
    }
    double operator[](int i) const {
        if (i == 0) return x;
        if (i == 1) return y;
        return z;
    }
};

// ─────────────────────────────────────────────────────────────
//  3-vector
// ─────────────────────────────────────────────────────────────
struct Vec3 : public Components3 {
    using Components3::Components3;

    Vec3& operator+=(const Vec3& o) {
        x += o.x;
        y += o.y;
        z += o.z;
        return *this;
    }
    Vec3& operator-=(const Vec3& o) {
        x -= o.x;
        y -= o.y;
        z -= o.z;
        return *this;
    }
    Vec3 cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    Vec3 unit() const {
        double n = norm();
        return (n > 0) ? Vec3{x / n, y / n, z / n} : Vec3{};
    }
};

inline Vec3 operator+(const Vec3& a, const Vec3& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}
inline Vec3 operator-(const Vec3& a, const Vec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}
inline Vec3 operator*(const Vec3& v, double s) {
    return {v.x * s, v.y * s, v.z * s};
}
inline Vec3 operator/(const Vec3& v, double s) {
    return {v.x / s, v.y / s, v.z / s};
}
inline Vec3 operator*(double s, const Vec3& v) { return v * s; }

/** @brief Elements of a dense matrix, stored by rows. */
class MatrixStorage {
public:
    int rows, cols;
    std::vector<double> data;

    MatrixStorage() : rows(0), cols(0) {}
    MatrixStorage(int r, int c, double val = 0.0)
        : rows(r), cols(c), data(r * c, val) {}

    double& operator()(int i, int j) { return data[i * cols + j]; }
    double operator()(int i, int j) const { return data[i * cols + j]; }

    void print(const char* name = "") const {
        std::cout << name << " (" << rows << "x" << cols << "):\n";
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++)
                std::cout << std::setw(PRINT_WIDTH) << std::scientific
                          << std::setprecision(PRINT_PRECISION)
                          << (*this)(i, j);
            std::cout << "\n";
        }
    }
};

// ─────────────────────────────────────────────────────────────
//  Dense matrix (row-major)
// ─────────────────────────────────────────────────────────────
class Matrix : public MatrixStorage {
public:
    using MatrixStorage::MatrixStorage;

    Matrix operator+(const Matrix& o) const {
        Matrix r(rows, cols);
        for (int i = 0; i < rows * cols; i++) r.data[i] = data[i] + o.data[i];
        return r;
    }
    Matrix operator-(const Matrix& o) const {
        Matrix r(rows, cols);
        for (int i = 0; i < rows * cols; i++) r.data[i] = data[i] - o.data[i];
        return r;
    }
    Matrix operator*(double s) const {
        Matrix r(rows, cols);
        for (int i = 0; i < rows * cols; i++) r.data[i] = data[i] * s;
        return r;
    }
    Matrix operator*(const Matrix& B) const {
        if (cols != B.rows)
            throw std::runtime_error("Matrix size mismatch in multiply");
        Matrix C(rows, B.cols, 0.0);
        for (int i = 0; i < rows; i++)
            for (int k = 0; k < cols; k++)
                for (int j = 0; j < B.cols; j++)
                    C(i, j) += (*this)(i, k) * B(k, j);
        return C;
    }
    Matrix transpose() const {
        Matrix T(cols, rows);
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++) T(j, i) = (*this)(i, j);
        return T;
    }

    static Matrix identity(int n) {
        Matrix I(n, n, 0.0);
        for (int i = 0; i < n; i++) I(i, i) = 1.0;
        return I;
    }
};

/// A(i, j) less the products of the first j columns of @p L.
inline double cholesky_remainder(const Matrix& A, const Matrix& L, int i,
                                 int j) {
    double s = A(i, j);
    for (int k = 0; k < j; k++) s -= L(i, k) * L(j, k);
    return s;
}

// ─────────────────────────────────────────────────────────────
//  Cholesky decomposition  (A = L L^T,  A symmetric positive definite)
//  Returns lower-triangular L. Throws if not SPD.
// ─────────────────────────────────────────────────────────────
inline Matrix cholesky(const Matrix& A) {
    int n = A.rows;
    Matrix L(n, n, 0.0);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++)
            L(i, j) = cholesky_remainder(A, L, i, j) / L(j, j);
        const double s = cholesky_remainder(A, L, i, i);
        if (s <= 0.0)
            throw std::runtime_error("Cholesky: matrix not positive definite");
        L(i, i) = std::sqrt(s);
    }
    return L;
}

/// Row of the largest |A(i, k)| for i >= k; throws if it is negligible.
inline int pivot_row(const Matrix& A, int k) {
    int p = k;
    double mx = std::abs(A(k, k));
    for (int i = k + 1; i < A.rows; i++)
        if (std::abs(A(i, k)) > mx) {
            mx = std::abs(A(i, k));
            p = i;
        }
    if (mx < SINGULAR_PIVOT)
        throw std::runtime_error("Singular matrix in solve_linear");
    return p;
}

/// Gaussian elimination below row @p k, applied to @p A and @p b.
inline void eliminate_below(Matrix& A, std::vector<double>& b, int k) {
    for (int i = k + 1; i < A.rows; i++) {
        double f = A(i, k) / A(k, k);
        for (int j = k; j < A.rows; j++) A(i, j) -= f * A(k, j);
        b[i] -= f * b[k];
    }
}

/// Solution of the upper-triangular system U x = b.
inline std::vector<double> back_substitute(const Matrix& U,
                                           const std::vector<double>& b) {
    int n = U.rows;
    std::vector<double> x(n);
    for (int i = n - 1; i >= 0; i--) {
        x[i] = b[i];
        for (int j = i + 1; j < n; j++) x[i] -= U(i, j) * x[j];
        x[i] /= U(i, i);
    }
    return x;
}

// ─────────────────────────────────────────────────────────────
//  LU decomposition with partial pivoting
//  Solves A x = b.
// ─────────────────────────────────────────────────────────────
inline std::vector<double> solve_linear(Matrix A, std::vector<double> b) {
    int n = A.rows;
    for (int k = 0; k < n; k++) {
        int p = pivot_row(A, k);
        for (int j = 0; j < n; j++) std::swap(A(k, j), A(p, j));
        std::swap(b[k], b[p]);
        eliminate_below(A, b, k);
    }
    return back_substitute(A, b);
}

// ─────────────────────────────────────────────────────────────
//  Matrix inverse via LU (small matrices ≤ 6x6)
// ─────────────────────────────────────────────────────────────
inline Matrix invert(const Matrix& A) {
    int n = A.rows;
    Matrix inv(n, n);
    for (int j = 0; j < n; j++) {
        std::vector<double> e(n, 0.0);
        e[j] = 1.0;
        auto col = solve_linear(A, e);
        for (int i = 0; i < n; i++) inv(i, j) = col[i];
    }
    return inv;
}

}  // namespace orbfit

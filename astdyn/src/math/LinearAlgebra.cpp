/**
 * @file LinearAlgebra.cpp
 * @brief Implementation of advanced linear algebra operations
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include <astdyn/math/LinearAlgebra.hpp>
#include <astdyn/core/Constants.hpp>
#include <Eigen/SVD>
#include <unsupported/Eigen/MatrixFunctions>
#include <cmath>

namespace astdyn::math {

// ============================================================================
// QR Decomposition
// ============================================================================

QRDecomposition qr_decompose(const MatrixXd& matrix) {
    Eigen::HouseholderQR<MatrixXd> qr(matrix);

    QRDecomposition result;
    result.Q = qr.householderQ();
    result.R = qr.matrixQR().triangularView<Eigen::Upper>();
    result.success = true;

    return result;
}

std::optional<VectorXd> qr_solve(const MatrixXd& matrix, const VectorXd& rhs) {
    if (matrix.rows() != rhs.size()) {
        return std::nullopt;
    }

    Eigen::ColPivHouseholderQR<MatrixXd> qr(matrix);
    if (!qr.isInvertible()) {
        return std::nullopt;
    }

    return qr.solve(rhs);
}

std::optional<MatrixXd> qr_invert(const MatrixXd& matrix) {
    if (matrix.rows() != matrix.cols()) {
        return std::nullopt;
    }

    Eigen::ColPivHouseholderQR<MatrixXd> qr(matrix);
    if (!qr.isInvertible()) {
        return std::nullopt;
    }

    MatrixXd identity = MatrixXd::Identity(matrix.rows(), matrix.cols());
    return qr.solve(identity);
}

// ============================================================================
// Singular Value Decomposition
// ============================================================================

SVDResult svd_decompose(const MatrixXd& matrix) {
    Eigen::JacobiSVD<MatrixXd> svd(matrix,
                                   Eigen::ComputeFullU | Eigen::ComputeFullV);

    SVDResult result;
    result.U = svd.matrixU();
    result.singular_values = svd.singularValues();
    result.V = svd.matrixV();
    result.success = true;

    return result;
}

MatrixXd pseudoinverse(const MatrixXd& matrix, double tolerance) {
    Eigen::JacobiSVD<MatrixXd> svd(matrix,
                                   Eigen::ComputeFullU | Eigen::ComputeFullV);

    VectorXd singular_values_inv = svd.singularValues();
    double threshold = tolerance * singular_values_inv(0);

    for (int i = 0; i < singular_values_inv.size(); ++i) {
        if (singular_values_inv(i) > threshold) {
            singular_values_inv(i) = 1.0 / singular_values_inv(i);
        } else {
            singular_values_inv(i) = 0.0;
        }
    }

    return svd.matrixV() * singular_values_inv.asDiagonal() *
           svd.matrixU().transpose();
}

// ============================================================================
// Eigenvalue Problems
// ============================================================================

EigenDecomposition eigen_symmetric(const MatrixXd& matrix) {
    Eigen::SelfAdjointEigenSolver<MatrixXd> solver(matrix);

    EigenDecomposition result;
    result.eigenvalues = solver.eigenvalues();
    result.eigenvectors = solver.eigenvectors();
    result.success = (solver.info() == Eigen::Success);

    return result;
}

EigenDecomposition eigen_general(const MatrixXd& matrix) {
    Eigen::EigenSolver<MatrixXd> solver(matrix);

    EigenDecomposition result;
    result.eigenvalues = solver.eigenvalues().real();
    result.eigenvectors = solver.eigenvectors().real();
    result.success = (solver.info() == Eigen::Success);

    return result;
}

namespace {

/// Rayleigh quotient of the unit vector @p v and its next iterate.
static std::pair<double, VectorXd> power_step(const MatrixXd& matrix,
                                              const VectorXd& v) {
    VectorXd next = matrix * v;
    const double eigenvalue = v.dot(next);
    next.normalize();
    return {eigenvalue, next};
}

}  // namespace

std::optional<std::pair<double, VectorXd>> power_iteration(
    const MatrixXd& matrix, int max_iterations, double tolerance) {
    if (matrix.rows() != matrix.cols()) {
        return std::nullopt;
    }
    std::pair<double, VectorXd> current{0.0, VectorXd::Random(matrix.rows())};
    current.second.normalize();
    for (int iter = 0; iter < max_iterations; ++iter) {
        auto next = power_step(matrix, current.second);
        if (std::abs(next.first - current.first) < tolerance) return next;
        current = std::move(next);
    }
    return std::nullopt;  // Did not converge
}

// ============================================================================
// LU Decomposition
// ============================================================================

LUDecomposition lu_decompose(const MatrixXd& matrix) {
    Eigen::FullPivLU<MatrixXd> lu(matrix);

    LUDecomposition result;
    result.L = lu.matrixLU().triangularView<Eigen::StrictlyLower>();
    result.L.diagonal() = VectorXd::Ones(matrix.rows());
    result.U = lu.matrixLU().triangularView<Eigen::Upper>();
    result.P = lu.permutationP();
    result.success = true;

    return result;
}

double determinant(const MatrixXd& matrix) { return matrix.determinant(); }

}  // namespace astdyn::math

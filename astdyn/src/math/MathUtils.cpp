/**
 * @file MathUtils.cpp
 * @brief Implementation of mathematical utility functions
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 */

#include <astdyn/math/MathUtils.hpp>
#include <astdyn/math/MathTolerances.hpp>
#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace astdyn::math {

// ============================================================================
// Matrix Inversion and Decomposition
// ============================================================================

std::optional<MatrixXd> cholesky_decompose(const MatrixXd& matrix) {
    if (matrix.rows() != matrix.cols()) {
        return std::nullopt;
    }

    Eigen::LLT<MatrixXd> llt(matrix);
    if (llt.info() != Eigen::Success) {
        return std::nullopt;
    }

    return llt.matrixL();
}

std::optional<MatrixXd> cholesky_invert(const MatrixXd& matrix) {
    if (matrix.rows() != matrix.cols()) {
        return std::nullopt;
    }

    Eigen::LLT<MatrixXd> llt(matrix);
    if (llt.info() != Eigen::Success) {
        return std::nullopt;
    }

    MatrixXd identity = MatrixXd::Identity(matrix.rows(), matrix.cols());
    return llt.solve(identity);
}

std::optional<MatrixXd> matrix_invert(const MatrixXd& matrix) {
    if (matrix.rows() != matrix.cols()) {
        return std::nullopt;
    }

    Eigen::FullPivLU<MatrixXd> lu(matrix);
    if (!lu.isInvertible()) {
        return std::nullopt;
    }

    return lu.inverse();
}

std::optional<Eigen::Matrix2d> invert_2x2(const Eigen::Matrix2d& matrix) {
    double det = matrix.determinant();

    if (std::abs(det) < SINGULARITY_THRESHOLD) {
        return std::nullopt;
    }

    Eigen::Matrix2d inverse;
    inverse(0, 0) = matrix(1, 1) / det;
    inverse(0, 1) = -matrix(0, 1) / det;
    inverse(1, 0) = -matrix(1, 0) / det;
    inverse(1, 1) = matrix(0, 0) / det;

    return inverse;
}

// ============================================================================
// Norms and Distance Metrics
// ============================================================================

double weighted_rms_norm(const VectorXd& vector,
                         const MatrixXd& weight_matrix) {
    if (vector.size() == 0) {
        return 0.0;
    }

    if (weight_matrix.rows() != vector.size() ||
        weight_matrix.cols() != vector.size()) {
        throw std::invalid_argument(
            "Weight matrix dimensions must match vector size");
    }

    double quadratic = vector.transpose() * weight_matrix * vector;
    return std::sqrt(quadratic / vector.size());
}

double rms_norm(const VectorXd& vector) {
    if (vector.size() == 0) {
        return 0.0;
    }

    return std::sqrt(vector.squaredNorm() / vector.size());
}

// ============================================================================
// Bilinear Forms and Products
// ============================================================================

double bilinear_form(const VectorXd& x, const MatrixXd& matrix,
                     const VectorXd& y) {
    if (x.size() != matrix.rows() || y.size() != matrix.cols()) {
        throw std::invalid_argument(
            "Incompatible dimensions for bilinear form");
    }

    return x.transpose() * matrix * y;
}

// ============================================================================
// Matrix Conversions and Transformations
// ============================================================================

MatrixXd convert_covariance(const MatrixXd& covariance,
                            const MatrixXd& jacobian) {
    // C_new = J * C_old * J^T
    return jacobian * covariance * jacobian.transpose();
}

std::optional<MatrixXd> convert_normal_matrix(const MatrixXd& normal_matrix,
                                              const MatrixXd& jacobian) {
    // N_new = J^(-T) * N_old * J^(-1)
    // = (J^(-1))^T * N_old * J^(-1)

    auto jacobian_inv = matrix_invert(jacobian);
    if (!jacobian_inv) {
        return std::nullopt;
    }

    return jacobian_inv->transpose() * normal_matrix * (*jacobian_inv);
}

MatrixXd propagate_normal_matrix(const MatrixXd& normal_matrix,
                                 const MatrixXd& state_transition) {
    // N(t) = Phi^(-T) * N(t0) * Phi^(-1)
    // where Phi is the state transition matrix

    auto result = convert_normal_matrix(normal_matrix, state_transition);
    if (!result) {
        throw std::runtime_error("State transition matrix is singular");
    }

    return *result;
}

}  // namespace astdyn::math

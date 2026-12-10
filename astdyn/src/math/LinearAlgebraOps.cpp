/**
 * @file LinearAlgebraOps.cpp
 * @brief Least squares fits, orthogonalization, matrix functions and block
 * operations declared in LinearAlgebra.hpp.
 */

#include <astdyn/math/LinearAlgebra.hpp>
#include <astdyn/core/Constants.hpp>
#include <Eigen/SVD>
#include <unsupported/Eigen/MatrixFunctions>
#include <cmath>

namespace astdyn::math {

// ============================================================================
// Least Squares
// ============================================================================

std::optional<VectorXd> least_squares(const MatrixXd& matrix,
                                      const VectorXd& rhs) {
    if (matrix.rows() != rhs.size()) {
        return std::nullopt;
    }

    Eigen::ColPivHouseholderQR<MatrixXd> qr(matrix);
    return qr.solve(rhs);
}

std::optional<VectorXd> weighted_least_squares(const MatrixXd& matrix,
                                               const VectorXd& rhs,
                                               const MatrixXd& weight_matrix) {
    // Transform to standard least squares: (W^{1/2} * A) * x = W^{1/2} * b
    Eigen::LLT<MatrixXd> llt(weight_matrix);
    if (llt.info() != Eigen::Success) {
        return std::nullopt;
    }

    MatrixXd sqrt_W = llt.matrixL();
    MatrixXd A_weighted = sqrt_W * matrix;
    VectorXd b_weighted = sqrt_W * rhs;

    return least_squares(A_weighted, b_weighted);
}

std::optional<std::pair<double, double>> linear_regression(const VectorXd& x,
                                                           const VectorXd& y) {
    if (x.size() != y.size() || x.size() < 2) {
        return std::nullopt;
    }

    int n = x.size();
    MatrixXd A(n, 2);
    A.col(0) = VectorXd::Ones(n);
    A.col(1) = x;

    auto solution = least_squares(A, y);
    if (!solution) {
        return std::nullopt;
    }

    return std::make_pair((*solution)(1),
                          (*solution)(0));  // (slope, intercept)
}

std::optional<std::tuple<double, double, double>> quadratic_fit(
    const VectorXd& x, const VectorXd& y) {
    if (x.size() != y.size() || x.size() < QUADRATIC_COEFFICIENTS) {
        return std::nullopt;
    }

    int n = x.size();
    MatrixXd A(n, QUADRATIC_COEFFICIENTS);
    A.col(0) = VectorXd::Ones(n);
    A.col(1) = x;
    A.col(2) = x.array().square();

    auto solution = least_squares(A, y);
    if (!solution) {
        return std::nullopt;
    }

    return std::make_tuple((*solution)(0), (*solution)(1), (*solution)(2));
}

// ============================================================================
// Orthogonalization
// ============================================================================

MatrixXd gram_schmidt(const MatrixXd& vectors) {
    MatrixXd orthogonal = vectors;
    int n = vectors.cols();

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            double projection = orthogonal.col(i).dot(orthogonal.col(j));
            orthogonal.col(i) -= projection * orthogonal.col(j);
        }
        orthogonal.col(i).normalize();
    }

    return orthogonal;
}

MatrixXd modified_gram_schmidt(const MatrixXd& vectors) {
    MatrixXd orthogonal = vectors;
    int n = vectors.cols();

    for (int i = 0; i < n; ++i) {
        orthogonal.col(i).normalize();

        for (int j = i + 1; j < n; ++j) {
            double projection = orthogonal.col(j).dot(orthogonal.col(i));
            orthogonal.col(j) -= projection * orthogonal.col(i);
        }
    }

    return orthogonal;
}

// ============================================================================
// Matrix Exponential and Logarithm
// ============================================================================

MatrixXd matrix_exp(const MatrixXd& matrix) { return matrix.exp(); }

std::optional<MatrixXd> matrix_log(const MatrixXd& matrix) {
    // Check if matrix is positive definite
    Eigen::SelfAdjointEigenSolver<MatrixXd> solver(matrix);
    if (solver.info() != Eigen::Success) {
        return std::nullopt;
    }

    if ((solver.eigenvalues().array() <= 0).any()) {
        return std::nullopt;  // Not positive definite
    }

    return matrix.log();
}

// ============================================================================
// Special Matrix Operations
// ============================================================================

MatrixXd extract_block(const MatrixXd& matrix, const BlockRegion& region) {
    return matrix.block(region.start_row, region.start_col, region.num_rows,
                        region.num_cols);
}

MatrixXd block_diagonal(const std::vector<MatrixXd>& blocks) {
    int total_rows = 0;
    int total_cols = 0;

    for (const auto& block : blocks) {
        total_rows += block.rows();
        total_cols += block.cols();
    }

    MatrixXd result = MatrixXd::Zero(total_rows, total_cols);

    int current_row = 0;
    int current_col = 0;

    for (const auto& block : blocks) {
        result.block(current_row, current_col, block.rows(), block.cols()) =
            block;
        current_row += block.rows();
        current_col += block.cols();
    }

    return result;
}

MatrixXd kronecker_product(const MatrixXd& A, const MatrixXd& B) {
    int m = A.rows();
    int n = A.cols();
    int p = B.rows();
    int q = B.cols();

    MatrixXd result(m * p, n * q);

    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            result.block(i * p, j * q, p, q) = A(i, j) * B;
        }
    }

    return result;
}

}  // namespace astdyn::math

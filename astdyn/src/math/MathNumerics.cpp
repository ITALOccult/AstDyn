/**
 * @file MathNumerics.cpp
 * @brief Numerical checks, statistics and angle utilities of MathUtils.hpp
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
// Numerical Utilities
// ============================================================================

double safe_divide(double numerator, double denominator, double default_value) {
    if (std::abs(denominator) < constants::EPSILON) {
        return default_value;
    }

    double result = numerator / denominator;

    // Check for overflow/underflow
    if (!std::isfinite(result)) {
        return default_value;
    }

    return result;
}

bool is_symmetric(const MatrixXd& matrix, double tolerance) {
    if (matrix.rows() != matrix.cols()) {
        return false;
    }

    for (int i = 0; i < matrix.rows(); ++i) {
        for (int j = i + 1; j < matrix.cols(); ++j) {
            if (std::abs(matrix(i, j) - matrix(j, i)) > tolerance) {
                return false;
            }
        }
    }

    return true;
}

bool is_positive_definite(const MatrixXd& matrix) {
    if (!is_symmetric(matrix)) {
        return false;
    }

    Eigen::SelfAdjointEigenSolver<MatrixXd> es(matrix);
    if (es.info() != Eigen::Success) {
        return false;
    }

    return (es.eigenvalues().array() > 0).all();
}

int matrix_rank(const MatrixXd& matrix, double tolerance) {
    Eigen::JacobiSVD<MatrixXd> svd(matrix);

    int rank = 0;
    double threshold = tolerance * svd.singularValues()(0);

    for (int i = 0; i < svd.singularValues().size(); ++i) {
        if (svd.singularValues()(i) > threshold) {
            rank++;
        }
    }

    return rank;
}

double condition_number(const MatrixXd& matrix) {
    Eigen::JacobiSVD<MatrixXd> svd(matrix);

    auto sv = svd.singularValues();
    if (sv.size() == 0 || sv(sv.size() - 1) < SINGULARITY_THRESHOLD) {
        return std::numeric_limits<double>::infinity();
    }

    return sv(0) / sv(sv.size() - 1);
}

// ============================================================================
// Statistical Functions
// ============================================================================

double standard_deviation(const VectorXd& vector, Deviation kind) {
    if (vector.size() <= 1) {
        return 0.0;
    }

    double mean_val = vector.mean();
    double variance = (vector.array() - mean_val).square().sum();

    int divisor =
        kind == Deviation::SAMPLE ? (vector.size() - 1) : vector.size();

    return std::sqrt(variance / divisor);
}

// uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
double standard_deviation(const VectorXd& vector, bool sample) {
    return standard_deviation(
        vector, sample ? Deviation::SAMPLE : Deviation::POPULATION);
}

double median(VectorXd vector) {
    if (vector.size() == 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::sort(vector.data(), vector.data() + vector.size());

    int mid = vector.size() / 2;
    if (vector.size() % 2 == 0) {
        return (vector(mid - 1) + vector(mid)) / 2.0;
    } else {
        return vector(mid);
    }
}

double covariance(const VectorXd& x, const VectorXd& y) {
    if (x.size() != y.size() || x.size() == 0) {
        throw std::invalid_argument("Vectors must have same non-zero size");
    }

    double mean_x = x.mean();
    double mean_y = y.mean();

    double cov = 0.0;
    for (int i = 0; i < x.size(); ++i) {
        cov += (x(i) - mean_x) * (y(i) - mean_y);
    }

    return cov / x.size();
}

double correlation(const VectorXd& x, const VectorXd& y) {
    double cov = covariance(x, y);
    double std_x = standard_deviation(x, Deviation::POPULATION);
    double std_y = standard_deviation(y, Deviation::POPULATION);

    if (std_x < SINGULARITY_THRESHOLD || std_y < SINGULARITY_THRESHOLD) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    return cov / (std_x * std_y);
}

// ============================================================================
// Angle Utilities
// ============================================================================

double normalize_angle_positive(double angle) {
    double normalized = std::fmod(angle, constants::TWO_PI);
    if (normalized < 0.0) {
        normalized += constants::TWO_PI;
    }
    return normalized;
}

double normalize_angle_symmetric(double angle) {
    double normalized = std::fmod(angle + constants::PI, constants::TWO_PI);
    if (normalized < 0.0) {
        normalized += constants::TWO_PI;
    }
    return normalized - constants::PI;
}

double angular_difference(double angle1, double angle2) {
    double diff = angle2 - angle1;
    return normalize_angle_symmetric(diff);
}

}  // namespace astdyn::math

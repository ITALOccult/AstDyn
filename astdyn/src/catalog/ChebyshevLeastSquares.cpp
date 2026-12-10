#include "ChebyshevLeastSquares.hpp"

#include <Eigen/Dense>
#include <algorithm>

namespace astdyn::catalog::integration {

namespace {

/// T[i][j] = T_j(tau_i), by the three-term recurrence.
Eigen::MatrixXd chebyshev_design(const std::vector<double>& t_samples,
                                 int columns) {
    const int N = static_cast<int>(t_samples.size());
    Eigen::MatrixXd A(N, columns);
    for (int i = 0; i < N; ++i) {
        double tau = t_samples[i];
        A(i, 0) = 1.0;
        if (columns > 1) A(i, 1) = tau;
        for (int j = 2; j < columns; ++j)
            A(i, j) = 2.0 * tau * A(i, j - 1) - A(i, j - 2);
    }
    return A;
}

}  // namespace

// Normal equations: the degree is small.
std::vector<double> cheby_fit(const std::vector<double>& t_samples,
                              const std::vector<double>& f_samples,
                              int degree) {
    const int N = static_cast<int>(t_samples.size());
    const int M = std::min(degree + 1, N);
    const Eigen::MatrixXd A = chebyshev_design(t_samples, M);
    Eigen::VectorXd b(N);
    for (int i = 0; i < N; ++i) b(i) = f_samples[i];
    Eigen::VectorXd x = (A.transpose() * A).ldlt().solve(A.transpose() * b);
    std::vector<double> coeffs(M);
    for (int j = 0; j < M; ++j) coeffs[j] = x(j);
    return coeffs;
}

}  // namespace astdyn::catalog::integration

#pragma once
/// Least-squares Chebyshev coefficients of sampled values.

#include <vector>

namespace astdyn::catalog::integration {

/// Coefficients of degree min(degree, N - 1) fitted to (tau_k, f_k), tau
/// normalised to [-1, 1].
std::vector<double> cheby_fit(const std::vector<double>& t_samples,
                              const std::vector<double>& f_samples, int degree);

}  // namespace astdyn::catalog::integration

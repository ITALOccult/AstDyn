#pragma once
/// Laplace coefficients b_s^(j)(alpha) and their alpha-derivatives, and the
/// Leverrier coefficients built from them.

#include <vector>

namespace astdyn::propagation::periodic {

/// b_s^(j) for j = 0..N and its first four derivatives (empty when unused).
struct LaplaceSeries {
    std::vector<double> value;
    std::vector<double> d1;
    std::vector<double> d2;
    std::vector<double> d3;
    std::vector<double> d4;
};

/// Series for s = 1/2 (b) and s = 3/2 (c).
struct LaplaceCoefficients {
    LaplaceSeries b;
    LaplaceSeries c;
};

/// Coefficients up to harmonic @p max_harmonic.
LaplaceCoefficients laplace_coefficients(double alpha, int max_harmonic,
                                         double tolerance);

/// Leverrier coefficients cl(k) of harmonic @p i (Fortran levco).
std::vector<double> leverrier_coefficients(int i,
                                           const LaplaceCoefficients& laplace,
                                           double alpha);

}  // namespace astdyn::propagation::periodic

/**
 * @file LaplaceCoefficients.cpp
 * @brief Laplace coefficients and their derivatives as power series in alpha.
 */

#include "LaplaceCoefficients.hpp"

#include <cmath>

#include "PlanetaryPerturbationTables.hpp"

namespace astdyn::propagation::periodic {
namespace {

/// A Laplace coefficient b_s^(j)(alpha) to sum.
struct LaplaceTerm {
    double s;
    int j;
    double alpha;
    double tolerance;
};

/// Product (s)(s+1)...(s+j-1)/j! times 2.
double leading_factor(const LaplaceTerm& term) {
    double z = 1.0;
    for (int l = 0; l < term.j; ++l) z *= (term.s + l) / (l + 1.0);
    return z;
}

/// b_s^(0) and its derivatives of order 0, 1 or 2 (j = 0 series).
double harmonic_zero(const LaplaceTerm& term, int order) {
    double sum = order == 0 ? 2.0 : 0.0;
    double cj = 0;
    double power = 2;
    double aku = 1;
    while (true) {
        const double f = (term.s + cj) / (cj + 1.0);
        aku *= term.alpha * term.alpha * f * f;
        double value = 2.0 * aku;
        if (order > 0) value *= power;
        if (order == SECOND_DERIVATIVE) value *= (power - 1.0);
        sum += value;
        if (std::abs(value) < term.tolerance || ++cj > MAX_SERIES_TERMS) break;
        power += 2;
    }
    return sum;
}

double harmonic(const LaplaceTerm& term) {
    const double z_val =
        leading_factor(term) * (2.0 * std::pow(term.alpha, term.j));
    double sum = 0;
    double z1 = 1.0, z2 = 1.0, count = 0.0, power_term = 1.0;
    for (int iexp = 2;; iexp += 2) {
        const double current = z_val * power_term;
        sum += current;
        z1 *= (term.s + count) / (count + 1.0);
        z2 *= (term.s + static_cast<double>(term.j) + count) /
              (static_cast<double>(term.j) + 1.0 + count);
        power_term = z1 * z2 * std::pow(term.alpha, iexp);
        if (std::abs(current) < term.tolerance && iexp > 2) break;
        if (++count > MAX_SERIES_TERMS) break;
    }
    return sum;
}

double harmonic_derivative(const LaplaceTerm& term, int order) {
    const double z = leading_factor(term) * 2.0;
    double sum = 0;
    double z1 = 1.0, z2 = 1.0, count = 0.0;
    double power_term = std::pow(term.alpha, term.j);
    for (int iexp = 0;;) {
        const double exponent = static_cast<double>(term.j) + iexp;
        double current = z;
        for (int m = 0; m < order; ++m) current *= exponent - m;
        current *= power_term;
        sum += current;
        z1 *= (term.s + count) / (count + 1.0);
        z2 *= (term.s + static_cast<double>(term.j) + count) /
              (static_cast<double>(term.j) + 1.0 + count);
        iexp += 2;
        power_term = z1 * z2 * std::pow(term.alpha, term.j + iexp);
        if (std::abs(current) < term.tolerance && iexp > 2) break;
        if (++count > MAX_SERIES_TERMS) break;
    }
    return sum;
}

/// Series of one s up to @p max_harmonic, with derivatives up to @p orders;
/// at j = 0 only up to @p zero_orders (higher ones stay 0, as in OrbFit).
LaplaceSeries series_of(LaplaceTerm term, int max_harmonic, int orders,
                        int zero_orders) {
    LaplaceSeries series;
    std::vector<double>* parts[] = {&series.value, &series.d1, &series.d2,
                                    &series.d3, &series.d4};
    for (int order = 0; order <= orders; ++order) {
        auto& values = *parts[order];
        values.assign(max_harmonic + 1, 0.0);
        term.j = 0;
        if (order <= zero_orders) values[0] = harmonic_zero(term, order);
        for (term.j = 1; term.j <= max_harmonic; ++term.j)
            values[term.j] =
                order == 0 ? harmonic(term) : harmonic_derivative(term, order);
    }
    return series;
}

}  // namespace

LaplaceCoefficients laplace_coefficients(double alpha, int max_harmonic,
                                         double tolerance) {
    LaplaceCoefficients laplace;
    laplace.b = series_of({S_HALF, 0, alpha, tolerance}, max_harmonic,
                          FOURTH_DERIVATIVE, SECOND_DERIVATIVE);
    laplace.c = series_of({S_THREE_HALVES, 0, alpha, tolerance}, max_harmonic,
                          SECOND_DERIVATIVE, FIRST_DERIVATIVE);
    return laplace;
}

}  // namespace astdyn::propagation::periodic

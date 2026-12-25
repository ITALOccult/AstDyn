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

/// Factor of alpha^power derived @p order times (0, 1 or 2).
double power_factor(int order, double power) {
    if (order == 0) return 1.0;
    return order == SECOND_DERIVATIVE ? power * (power - 1.0) : power;
}

/// b_s^(0) and its derivatives of order 0, 1 or 2 (j = 0 series).
double harmonic_zero(const LaplaceTerm& term, int order) {
    double sum = order == 0 ? 2.0 : 0.0;
    double cj = 0;
    double aku = 1;
    while (true) {
        const double f = (term.s + cj) / (cj + 1.0);

        aku *= term.alpha * term.alpha * f * f;
        const double value = 2.0 * aku * power_factor(order, 2.0 * cj + 2.0);
        sum += value;
        if (std::abs(value) < term.tolerance || ++cj > MAX_SERIES_TERMS) break;
    }
    return sum;
}

/// Coefficient products and power of alpha of the next term of a series.
struct SeriesTerm {
    double z1 = 1.0;
    double z2 = 1.0;
    double count = 0.0;
    double power = 1.0;
};

/// Moves @p next on by one term; its powers of alpha start at @p first.
void advance(SeriesTerm& next, const LaplaceTerm& term, int first) {
    const double count = next.count;
    next.z1 *= (term.s + count) / (count + 1.0);
    next.z2 *= (term.s + static_cast<double>(term.j) + count) /
               (static_cast<double>(term.j) + 1.0 + count);
    next.count = count + 1.0;
    next.power =
        next.z1 * next.z2 * std::pow(term.alpha, first + 2.0 * next.count);
}

/// The last term was small enough, and it was not the first one.
bool is_converged(double current, const SeriesTerm& next,
                  const LaplaceTerm& term) {
    return std::abs(current) < term.tolerance && next.count > 1.0;
}

double harmonic(const LaplaceTerm& term) {
    const double z_val =
        leading_factor(term) * (2.0 * std::pow(term.alpha, term.j));
    double sum = 0;
    SeriesTerm next;
    while (true) {
        const double current = z_val * next.power;
        sum += current;
        advance(next, term, 0);
        if (is_converged(current, next, term)) break;
        if (next.count > MAX_SERIES_TERMS) break;
    }
    return sum;
}

/// Product e (e-1) ... of @p order factors, times @p z.
double falling_product(double z, double exponent, int order) {
    for (int m = 0; m < order; ++m) z *= exponent - m;
    return z;
}

double harmonic_derivative(const LaplaceTerm& term, int order) {
    const double z = leading_factor(term) * 2.0;
    double sum = 0;
    SeriesTerm next;
    next.power = std::pow(term.alpha, term.j);
    while (true) {
        const double current =
            falling_product(z, term.j + 2.0 * next.count, order) * next.power;
        sum += current;
        advance(next, term, term.j);
        if (is_converged(current, next, term)) break;
        if (next.count > MAX_SERIES_TERMS) break;
    }
    return sum;
}

/// Harmonics 1 to @p max_harmonic of a derivative; harmonic 0 left null.
std::vector<double> harmonics(LaplaceTerm term, int max_harmonic, int order) {
    std::vector<double> values(max_harmonic + 1, 0.0);
    for (term.j = 1; term.j <= max_harmonic; ++term.j)
        values[term.j] =
            order == 0 ? harmonic(term) : harmonic_derivative(term, order);
    return values;
}

/// Series of one s up to @p max_harmonic, with derivatives up to @p orders;
/// at j = 0 only up to @p zero_orders (higher ones stay 0, as in OrbFit).
LaplaceSeries series_of(LaplaceTerm term, int max_harmonic, int orders,
                        int zero_orders) {
    LaplaceSeries series;
    std::vector<double>* parts[] = {&series.value, &series.d1, &series.d2,
                                    &series.d3, &series.d4};
    for (int order = 0; order <= orders; ++order) {
        *parts[order] = harmonics(term, max_harmonic, order);
        if (order <= zero_orders)
            parts[order]->front() = harmonic_zero(term, order);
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

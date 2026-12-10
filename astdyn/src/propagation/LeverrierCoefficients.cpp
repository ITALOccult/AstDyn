/**
 * @file LeverrierCoefficients.cpp
 * @brief Leverrier coefficients cl(k) of one harmonic (Fortran levco).
 */

#include <cmath>
#include <cstdlib>

#include "LaplaceCoefficients.hpp"
#include "PlanetaryPerturbationTables.hpp"

namespace astdyn::propagation::periodic {
namespace {

/// b_{1/2}^(j) and its derivatives at one harmonic j, with i as a double.
struct HarmonicB {
    double di;
    double b, b1, b2, b3, b4;
};

HarmonicB harmonic_b(const LaplaceSeries& b, int i) {
    const int j = std::abs(i);
    return {
        static_cast<double>(i), b.value[j], b.d1[j], b.d2[j], b.d3[j], b.d4[j]};
}

double cl4(const HarmonicB& h) {
    const double di = h.di;
    return (CL4_I2 * di * di + CL_I4 * std::pow(di, FOURTH_POWER)) * h.b /
               EIGHTH -
           di * di * (h.b1 + h.b2) + h.b3 / 2.0 + h.b4 / EIGHTH;
}

double cl5(const HarmonicB& h) {
    const double di = h.di;
    return CL5_I4 * std::pow(di, FOURTH_POWER) * h.b +
           (2.0 - CL5_B1_I2 * di * di) * h.b1 +
           (CL5_B2 - CL5_B2_I2 * di * di) * h.b2 + CL5_B3 * h.b3 + h.b4 / 2.0;
}

double cl6(const HarmonicB& h) {
    const double di = h.di;
    return (CL6_I2 * di * di + CL_I4 * std::pow(di, FOURTH_POWER)) * h.b /
               EIGHTH +
           CL6_B1 * (1.0 - di * di) * h.b1 +
           (CL6_B2 - 2.0 * di * di) * h.b2 / 2.0 + CL6_B3 * h.b3 +
           h.b4 / EIGHTH;
}

void set_b_terms(const HarmonicB& h, double pai, std::vector<double>& cl) {
    const double di = h.di;
    cl[1] = pai * h.b / 2.0;
    cl[2] = pai * (-2.0 * di * di * h.b + h.b1 + h.b2 / 2.0);
    cl[CL3] = cl[2];
    cl[CL4] = pai * cl4(h);
    cl[CL5] = pai * cl5(h);
    cl[CL6] = pai * cl6(h);
    cl[CL21] = pai * ((2.0 * di + CL21_I2 * di * di) * h.b - 2.0 * h.b1 - h.b2);
}

void set_c_terms(const LaplaceSeries& c, int i, double alpha,
                 std::vector<double>& cl) {
    const double pai = constants::PI;
    const double di = static_cast<double>(i);
    const int j1 = std::abs(i - 1), j2 = std::abs(i + 1);
    cl[CL11] = -alpha * pai / QUARTER_DIVISOR * (c.value[j1] + c.value[j2]);
    cl[CL12] = alpha * pai *
               ((di * di - CL12_I2) * (c.value[j1] + c.value[j2]) -
                (c.d1[j1] + c.d1[j2]) - CL12_C2 * (c.d2[j1] + c.d2[j2]));
}

}  // namespace

std::vector<double> leverrier_coefficients(int i,
                                           const LaplaceCoefficients& laplace,
                                           double alpha) {
    std::vector<double> cl(CL_SIZE, 0.0);
    set_b_terms(harmonic_b(laplace.b, i), constants::PI, cl);
    set_c_terms(laplace.c, i, alpha, cl);
    return cl;
}

}  // namespace astdyn::propagation::periodic

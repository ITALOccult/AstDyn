/**
 * @file SpkChebyshev.cpp
 * @brief Chebyshev evaluation of SPK type 2 and type 21 records.
 */

#include "SpkChebyshev.hpp"

namespace astdyn::io::spk {
namespace {

/// Chebyshev polynomials T_k(x) and their derivatives U_k = dT_k/dx.
struct ChebyshevValues {
    std::vector<double> value;
    std::vector<double> derivative;
};

ChebyshevValues chebyshev_values(double x, int n) {
    ChebyshevValues chebyshev{std::vector<double>(n), std::vector<double>(n)};
    auto& t = chebyshev.value;
    auto& u = chebyshev.derivative;
    t[0] = 1.0;
    t[1] = x;
    u[0] = 0.0;
    u[1] = 1.0;
    for (int k = 2; k < n; ++k) {
        t[k] = 2.0 * x * t[k - 1] - t[k - 2];
        u[k] = 2.0 * x * u[k - 1] - u[k - 2] + 2.0 * t[k - 1];
    }
    return chebyshev;
}

/// Sum of n coefficients from @p first times @p basis.
double series(const std::vector<double>& record, int first,
              const std::vector<double>& basis) {
    double sum = 0.0;
    for (std::size_t k = 0; k < basis.size(); ++k)
        sum += record[first + k] * basis[k];
    return sum;
}

}  // namespace

StateVector type2_state(const std::vector<double>& record, int rsize,
                        double et) {
    const double radius = record[1];
    const double x = (et - record[0]) / radius;
    const int n = (rsize - TYPE2_RECORD_HEADER) / AXES;
    const ChebyshevValues chebyshev = chebyshev_values(x, n);
    StateVector state = StateVector::Zero();
    for (int i = 0; i < AXES; ++i) {
        const int first = TYPE2_RECORD_HEADER + i * n;
        state[i] = series(record, first, chebyshev.value);
        state[i + AXES] = series(record, first, chebyshev.derivative);
        state[i + AXES] /= radius;
    }
    return state;
}

StateVector type21_state(const std::vector<double>& record, double et) {
    const int n = static_cast<int>(record[2]);
    const double x = (et - record[0]) / record[1];
    const ChebyshevValues chebyshev = chebyshev_values(x, n);
    StateVector state = StateVector::Zero();
    for (int i = 0; i < AXES; ++i) {
        const int position = TYPE21_RECORD_HEADER + i * n;
        state[i] = series(record, position, chebyshev.value);
        state[i + AXES] = series(record, position + AXES * n, chebyshev.value);
    }
    return state;
}

}  // namespace astdyn::io::spk

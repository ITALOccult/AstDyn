/**
 * @file SpkChebyshev.cpp
 * @brief Chebyshev evaluation of SPK type 2 and type 21 records.
 */

#include "SpkChebyshev.hpp"

namespace astdyn::io::spk {
namespace {

/// Chebyshev polynomial T_k(x) and its derivative, for one k. Nothing is
/// allocated: a fit evaluates millions of records.
struct ChebyshevTerm {
    double value;
    double derivative;
};

/// T_k and T_k-1, enough to step up in k.
struct ChebyshevPair {
    ChebyshevTerm current;
    ChebyshevTerm previous;
};

/// k = 0, with the T_-1 from which stepped_up() gives exactly T_1 = x.
ChebyshevPair first_pair(double x) { return {{1.0, 0.0}, {x, 1.0}}; }

ChebyshevPair stepped_up(const ChebyshevPair& pair, double x) {
    const auto& [term, before] = pair;
    return {{2.0 * x * term.value - before.value,
             2.0 * x * term.derivative - before.derivative + 2.0 * term.value},
            term};
}

/// The k-th coefficient of each axis, @p stride apart.
struct AxisCoefficients {
    const double* first;
    std::size_t stride;
};

void add_term(StateVector& state, const ChebyshevTerm& term,
              const AxisCoefficients& coefficients) {
    for (int axis = 0; axis < AXES; ++axis) {
        const double coefficient =
            coefficients.first[axis * coefficients.stride];
        state[axis] += coefficient * term.value;
        state[axis + AXES] += coefficient * term.derivative;
    }
}

/// The series of the three axes at @p x, then their derivatives.
StateVector series(std::span<const double> coefficients, double x) {
    const std::size_t count = coefficients.size() / AXES;
    ChebyshevPair pair = first_pair(x);
    StateVector sum = StateVector::Zero();
    for (std::size_t k = 0; k < count; ++k) {
        add_term(sum, pair.current, {coefficients.data() + k, count});
        pair = stepped_up(pair, x);
    }
    return sum;
}

}  // namespace

StateVector type2_state(std::span<const double> record, double et) {
    const double radius = record[1];
    StateVector state = series(record.subspan(TYPE2_RECORD_HEADER),
                               (et - record[0]) / radius);
    state.tail<AXES>() /= radius;
    return state;
}

}  // namespace astdyn::io::spk

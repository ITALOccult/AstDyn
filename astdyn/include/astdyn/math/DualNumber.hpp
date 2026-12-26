/**
 * @file DualNumber.hpp
 * @brief Automatic differentiation via Dual Numbers (Vectorized for Gradient).
 */

#ifndef ASTDYN_MATH_DUAL_NUMBER_HPP
#define ASTDYN_MATH_DUAL_NUMBER_HPP

#include "astdyn/core/Dimensions.hpp"

#include <cmath>
#include <iostream>
#include <vector>
#include <array>

namespace astdyn::math {

/**
 * @brief Dual number with N independent variables for gradient computation.
 *
 * Represents f = val + sum(der[i] * epsilon[i]), where epsilon[i]*epsilon[j] =
 * 0.
 */
template <int N>
class DualV {
public:
    double val;
    std::array<double, N> der;

    constexpr DualV(double v = 0.0) : val(v) { der.fill(0.0); }

    static constexpr DualV variable(int i, double v) {
        DualV res(v);
        res.der[i] = 1.0;
        return res;
    }

    // Arithmetic
    constexpr DualV operator+(const DualV& o) const {
        DualV res;
        res.val = val + o.val;
        for (int i = 0; i < N; ++i) res.der[i] = der[i] + o.der[i];
        return res;
    }

    constexpr DualV operator-(const DualV& o) const {
        DualV res;
        res.val = val - o.val;
        for (int i = 0; i < N; ++i) res.der[i] = der[i] - o.der[i];
        return res;
    }

    constexpr DualV operator*(const DualV& o) const {
        DualV res;
        res.val = val * o.val;
        for (int i = 0; i < N; ++i)
            res.der[i] = val * o.der[i] + der[i] * o.val;
        return res;
    }

    constexpr DualV operator/(const DualV& o) const {
        DualV res;
        res.val = val / o.val;
        double o2 = o.val * o.val;
        for (int i = 0; i < N; ++i)
            res.der[i] = (der[i] * o.val - val * o.der[i]) / o2;
        return res;
    }
};

// Arithmetic with a scalar and elementary functions (chain rule).

template <int N>
constexpr DualV<N> operator+(const DualV<N>& d, double v) {
    DualV<N> r = d;
    r.val += v;
    return r;
}

template <int N>
constexpr DualV<N> operator-(const DualV<N>& d, double v) {
    DualV<N> r = d;
    r.val -= v;
    return r;
}

template <int N>
constexpr DualV<N> operator*(const DualV<N>& d, double v) {
    DualV<N> r = d;
    r.val *= v;
    for (auto& derivative : r.der) derivative *= v;
    return r;
}

template <int N>
constexpr DualV<N> operator/(const DualV<N>& d, double v) {
    DualV<N> r = d;
    r.val /= v;
    for (auto& derivative : r.der) derivative /= v;
    return r;
}

template <int N>
constexpr DualV<N> operator+(double v, const DualV<N>& d) { return d + v; }

template <int N>
constexpr DualV<N> operator-(double v, const DualV<N>& d) {
    DualV<N> r;
    r.val = v - d.val;
    for (int i = 0; i < N; ++i) r.der[i] = -d.der[i];
    return r;
}

template <int N>
constexpr DualV<N> operator*(double v, const DualV<N>& d) { return d * v; }

template <int N>
constexpr DualV<N> operator/(double v, const DualV<N>& d) {
    DualV<N> r;
    r.val = v / d.val;
    double d2 = d.val * d.val;
    for (int i = 0; i < N; ++i) r.der[i] = -v * d.der[i] / d2;
    return r;
}

template <int N>
DualV<N> sin(const DualV<N>& d) {
    DualV<N> r;
    r.val = std::sin(d.val);
    double c = std::cos(d.val);
    for (int i = 0; i < N; ++i) r.der[i] = c * d.der[i];
    return r;
}

template <int N>
DualV<N> cos(const DualV<N>& d) {
    DualV<N> r;
    r.val = std::cos(d.val);
    double s = -std::sin(d.val);
    for (int i = 0; i < N; ++i) r.der[i] = s * d.der[i];
    return r;
}

template <int N>
DualV<N> sqrt(const DualV<N>& d) {
    DualV<N> r;
    r.val = std::sqrt(d.val);
    double f = 1.0 / (2.0 * r.val);
    for (int i = 0; i < N; ++i) r.der[i] = d.der[i] * f;
    return r;
}

template <int N>
DualV<N> pow(const DualV<N>& d, double p) {
    DualV<N> r;
    r.val = std::pow(d.val, p);
    double f = p * std::pow(d.val, p - 1.0);
    for (int i = 0; i < N; ++i) r.der[i] = d.der[i] * f;
    return r;
}

template <int N>
DualV<N> abs(const DualV<N>& d) {
    DualV<N> r;
    r.val = std::abs(d.val);
    double s = (d.val >= 0) ? 1.0 : -1.0;
    for (int i = 0; i < N; ++i) r.der[i] = d.der[i] * s;
    return r;
}

template <int N>
DualV<N> exp(const DualV<N>& d) {
    DualV<N> r;
    r.val = std::exp(d.val);
    for (int i = 0; i < N; ++i) r.der[i] = r.val * d.der[i];
    return r;
}

template <int N>
DualV<N> log(const DualV<N>& d) {
    DualV<N> r;
    r.val = std::log(d.val);
    for (int i = 0; i < N; ++i) r.der[i] = d.der[i] / d.val;
    return r;
}

template <int N>
DualV<N> atan2(const DualV<N>& y, const DualV<N>& x) {
    DualV<N> r;
    r.val = std::atan2(y.val, x.val);
    double d2 = x.val * x.val + y.val * y.val;
    for (int i = 0; i < N; ++i)
        r.der[i] = (x.val * y.der[i] - y.val * x.der[i]) / d2;
    return r;
}

/// Gradient with respect to a six-element orbital state.
using Dual6 = DualV<STATE_SIZE>;

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_DUAL_NUMBER_HPP

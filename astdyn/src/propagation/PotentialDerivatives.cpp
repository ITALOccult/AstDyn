/**
 * @file PotentialDerivatives.cpp
 * @brief Closed-form U_ij and U_ijk (Keplerian + solar J2 + N-body).
 *
 * The J2 forms reproduce the AAS Hessian (Eq. A20) on one contraction; the
 * third-derivative closed forms are Eqs. (B1)-(B3) of the occultation paper,
 * cross-checked numerically against finite differences of U_ij.
 */

#include "astdyn/propagation/PotentialDerivatives.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/PotentialDerivativeCoefficients.hpp"

namespace astdyn::propagation {

using astdyn::Matrix3d;
using astdyn::Vector3d;
using astdyn::math::Tensor3;
using namespace potential;

namespace {

/// Index triple (i, j, k) of a third-derivative element.
struct TensorIndex {
    int i, j, k;
};

/// delta_ij rh_k + delta_ik rh_j + delta_jk rh_i.
double symmetric_delta_sum(const Vector3d& rh, TensorIndex x) {
    return (x.i == x.j) * rh[x.k] + (x.i == x.k) * rh[x.j] +
           (x.j == x.k) * rh[x.i];
}

/// Tensor with element(i, j, k) at every index.
template <class Element>
Tensor3 tensor_from(const Element& element) {
    Tensor3 T;
    for (int i = 0; i < SPACE_DIMENSIONS; ++i)
        for (int j = 0; j < SPACE_DIMENSIONS; ++j)
            for (int k = 0; k < SPACE_DIMENSIONS; ++k)
                T(i, j, k) = element(TensorIndex{i, j, k});
    return T;
}

/// C = 1/2 mu J2 R_eq^2.
double j2_C(double mu, double j2, double r_eq) {
    return J2_POTENTIAL_FACTOR * mu * j2 * r_eq * r_eq;
}

/// Pole terms S1 ... S4 of U_ijk for J2 (pole = +z).
struct J2PoleSums {
    double S1, S2, S3, S4;
};

J2PoleSums j2_pole_sums(const Vector3d& rh, TensorIndex x) {
    const double diz = (x.i == 2), djz = (x.j == 2), dkz = (x.k == 2);
    return {symmetric_delta_sum(rh, x),
            diz * djz * rh[x.k] + diz * dkz * rh[x.j] + djz * dkz * rh[x.i],
            diz * (x.j == x.k) + djz * (x.i == x.k) + dkz * (x.i == x.j),
            diz * rh[x.j] * rh[x.k] + djz * rh[x.i] * rh[x.k] +
                dkz * rh[x.i] * rh[x.j]};
}

/// U_ijk / pref of the J2 potential at unit vector @p rh.
double j2_third_element(const Vector3d& rh, TensorIndex x) {
    const double z = rh[2];  // zeta = cos(theta)
    const J2PoleSums s = j2_pole_sums(rh, x);
    return J2_T_S1 * (1.0 - J2_T_S1_ZETA2 * z * z) * s.S1 -
           J2_T_RADIAL * (1.0 - J2_T_RADIAL_ZETA2 * z * z) * rh[x.i] *
               rh[x.j] * rh[x.k] +
           J2_T_S2 * s.S2 + J2_T_S3 * z * s.S3 - J2_T_S4 * z * s.S4;
}

}  // namespace

// ---- Keplerian U = -mu/r ------------------------------------------------
Matrix3d kepler_hessian(const Vector3d& u, double mu) {
    const double r = u.norm();
    const Vector3d rh = u / r;
    // U_ij = (mu/r^3)(delta_ij - 3 rh_i rh_j)
    return (mu / (r * r * r)) *
           (Matrix3d::Identity() -
            KEPLER_HESSIAN_RADIAL * rh * rh.transpose());
}

Tensor3 kepler_third(const Vector3d& u, double mu) {
    const double r = u.norm();
    const Vector3d rh = u / r;
    const double c = KEPLER_THIRD_SCALE * mu / (r * r * r * r);
    return tensor_from([&](TensorIndex x) {
        return c * (KEPLER_THIRD_RADIAL * rh[x.i] * rh[x.j] * rh[x.k] -
                    symmetric_delta_sum(rh, x));
    });
}

// ---- Solar J2 (pole = +z) -----------------------------------------------
Matrix3d j2_hessian(const Vector3d& r, double mu, double j2, double r_eq) {
    const double rn = r.norm();
    const Vector3d rh = r / rn;
    const double zeta = rh[2];
    const Vector3d dz(0.0, 0.0, 1.0);
    Matrix3d H = (J2_H_ZETA2 * zeta * zeta - J2_H_IDENTITY) *
                 Matrix3d::Identity();
    H += J2_H_RADIAL * rh * rh.transpose();
    H += -J2_H_POLE * dz * dz.transpose();
    H += J2_H_MIXED * zeta * (dz * rh.transpose() + rh * dz.transpose());
    H += -J2_H_ZETA2_RADIAL * zeta * zeta * rh * rh.transpose();
    return (j2_C(mu, j2, r_eq) / std::pow(rn, J2_HESSIAN_POWER)) * H;
}

Tensor3 j2_third(const Vector3d& r, double mu, double j2, double r_eq) {
    const double rn = r.norm();
    const Vector3d rh = r / rn;
    const double pref = j2_C(mu, j2, r_eq) / std::pow(rn, J2_THIRD_POWER);
    return tensor_from([&](TensorIndex x) {
        return pref * j2_third_element(rh, x);
    });
}

}  // namespace astdyn::propagation

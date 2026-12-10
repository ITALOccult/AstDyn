#ifndef ASTDYN_PROPAGATION_POTENTIAL_DERIVATIVE_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_POTENTIAL_DERIVATIVE_COEFFICIENTS_HPP

// Coefficients of the closed-form second and third derivatives of the
// Keplerian and solar J2 potentials (occultation paper, Eqs. B1-B3).
// Values only, no functions.

namespace astdyn::propagation::potential {

// Keplerian: U_ij = (mu/r^3)(delta_ij - 3 rh_i rh_j),
// U_ijk = (3 mu / r^4)(5 rh_i rh_j rh_k - S1)
constexpr double KEPLER_HESSIAN_RADIAL = 3.0;
constexpr double KEPLER_THIRD_SCALE = 3.0;
constexpr double KEPLER_THIRD_RADIAL = 5.0;

// J2: C = 1/2 mu J2 R_eq^2
constexpr double J2_POTENTIAL_FACTOR = 0.5;
constexpr int J2_HESSIAN_POWER = 5;
constexpr int J2_THIRD_POWER = 6;

// J2 Hessian terms
constexpr double J2_H_ZETA2 = 15.0;
constexpr double J2_H_IDENTITY = 3.0;
constexpr double J2_H_RADIAL = 15.0;
constexpr double J2_H_POLE = 6.0;
constexpr double J2_H_MIXED = 30.0;
constexpr double J2_H_ZETA2_RADIAL = 105.0;

// J2 third-derivative terms
constexpr double J2_T_S1 = 15.0;
constexpr double J2_T_S1_ZETA2 = 7.0;
constexpr double J2_T_RADIAL = 105.0;
constexpr double J2_T_RADIAL_ZETA2 = 9.0;
constexpr double J2_T_S2 = 30.0;
constexpr double J2_T_S3 = 30.0;
constexpr double J2_T_S4 = 210.0;

}  // namespace astdyn::propagation::potential

#endif  // ASTDYN_PROPAGATION_POTENTIAL_DERIVATIVE_COEFFICIENTS_HPP

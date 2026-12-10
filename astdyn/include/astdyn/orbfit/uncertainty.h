#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "element_partials.h"
#include "integrator.h"
#include "differential_corrections.h"
#include "confidence_ellipsoid.h"
#include "close_approach.h"
#include <cmath>
#include <vector>

namespace orbfit {

/// Approximate Earth orbit of moid_estimate at @p t_ref.
inline OrbitalElements moid_earth_orbit(double t_ref) {
    OrbitalElements earth;
    earth.a = 1.0;
    earth.e = MOID_EARTH_ECCENTRICITY;
    earth.i = 0.0;
    earth.Omega = 0.0;
    earth.omega = MOID_EARTH_PERIHELION_ARG_RAD;
    earth.M0 = 0.0;
    earth.epoch = t_ref;
    return earth;
}

/// Grid of mean anomalies shared by both orbits.
struct AnomalyGrid {
    int size;
    double t_ref;
};

/// Position on @p el at grid point @p j of @p grid.
inline Vec3 grid_position(OrbitalElements el, int j, AnomalyGrid grid) {
    el.M0 = 2.0 * M_PI * j / grid.size;
    return elements_to_state(el, grid.t_ref).pos;
}

/// Smallest distance from @p pos to the grid points of @p earth.
inline double closest_on_grid(const Vec3& pos, const OrbitalElements& earth,
                              AnomalyGrid grid) {
    double closest = MOID_START_AU;
    for (int k = 0; k < grid.size; k++) {
        const double d = (pos - grid_position(earth, k, grid)).norm();
        if (d < closest) closest = d;
    }
    return closest;
}

/// Minimum orbit intersection distance with the Earth by grid search
/// over the mean anomalies of both orbits [AU].
inline double moid_estimate(const OrbitalElements& el,
                            double t_ref = JD_J2000,
                            int grid = MOID_DEFAULT_GRID) {
    const OrbitalElements earth = moid_earth_orbit(t_ref);
    double moid = MOID_START_AU;
    for (int j = 0; j < grid; j++) {
        const double d = closest_on_grid(
            grid_position(el, j, {grid, t_ref}), earth, {grid, t_ref});
        if (d < moid) moid = d;
    }
    return moid;
}

/// Palermo scale PS = log10(p_impact / (f_bg T_warning)), with
/// f_bg = 0.03 E^-0.8 impacts/yr for the impact energy E [MT].
inline double palermo_scale(
    double p_impact, double t_warning_yr,
    double diameter_km = PALERMO_REFERENCE_DIAMETER_KM) {
    const double energy_MT =
        std::pow(diameter_km / PALERMO_REFERENCE_DIAMETER_KM, CUBE_EXPONENT) *
        PALERMO_REFERENCE_ENERGY_MT;
    const double f_bg =
        PALERMO_BACKGROUND_RATE * std::pow(energy_MT, PALERMO_ENERGY_EXPONENT);
    const double p_bg = f_bg * t_warning_yr;
    if (p_bg <= 0 || p_impact <= 0) return PALERMO_UNDEFINED;
    return std::log10(p_impact / p_bg);
}

/// State transition matrix of @p stm as a 6x6 Matrix.
inline Matrix stm_matrix(const StateSTM& stm) {
    Matrix Phi(STATE_COMPONENTS, STATE_COMPONENTS);
    for (int i = 0; i < STATE_COMPONENTS; i++)
        for (int j = 0; j < STATE_COMPONENTS; j++)
            Phi(i, j) = stm.Phi[i * STATE_COMPONENTS + j];
    return Phi;
}

/// M C M^T.
inline Matrix congruence(const Matrix& M, const Matrix& C) {
    return M * C * M.transpose();
}

/// Inverse of the element Jacobian of the state @p y at @p t.
inline Matrix inverse_jacobian_at(const State6& y, double t) {
    const OrbitalElements el = state_to_elements(state_vector_of(y, t));
    return invert(elements_jacobian(el, t));
}

/// Element covariance @p C_in at the epoch of @p el propagated to
/// @p t_prop through the STM: C_out = Phi C Phi^T in Cartesian space.
inline Matrix propagate_covariance(const Matrix& C_in,
                                   const OrbitalElements& el, double t_prop,
                                   const IntegratorOptions& iopt = {}) {
    const StateSTM stm =
        propagate_stm(elements_to_state(el, el.epoch), t_prop, iopt);
    const Matrix J = elements_jacobian(el, el.epoch);
    invert(J);  // throws when J is singular, as before (result unused)
    const Matrix cartesian_out =
        congruence(stm_matrix(stm), congruence(J, C_in));
    return congruence(inverse_jacobian_at(stm.y, t_prop), cartesian_out);
}

}  // namespace orbfit

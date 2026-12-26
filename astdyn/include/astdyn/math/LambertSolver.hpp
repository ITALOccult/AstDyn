/**
 * @file LambertSolver.hpp
 * @brief Solving Lambert's problem (Boundary Value Problem) in astrodynamics.
 */

#ifndef ASTDYN_MATH_LAMBERT_SOLVER_HPP
#define ASTDYN_MATH_LAMBERT_SOLVER_HPP

#include <Eigen/Dense>
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/math/frame_algebra.hpp"

namespace astdyn::math {

/** @brief Universal variable iteration of the Lambert problem. */
class LambertIteration {
protected:
    struct Geometry;
    struct PsiBracket;
    static double C(double z);
    static double S(double z);
    static double y_of(const Geometry& g, double psi);
    static double flight_time_days(const Geometry& g, double psi, double y);
    static PsiBracket raise_lower_bound(const Geometry& g, PsiBracket b);
    static double universal_psi(const Geometry& g);
    /// Velocity [AU/day] at @p r1_au on the transfer to @p r2_au.
    static Eigen::Vector3d start_velocity_au_d(const Geometry& g,
                                               const Eigen::Vector3d& r1_au,
                                               const Eigen::Vector3d& r2_au);
};

/**
 * @brief Solver for Lambert's problem (2-point boundary value problem).
 *
 * Given two positions r1, r2 and a time interval dt, finds the velocity v1.
 */
class LambertSolver : public LambertIteration {
public:
    /// Prograde (short-way, counter-clockwise) transfer velocity at r1.
    static math::Vector3<core::GCRF, physics::Velocity> solve(
        const math::Vector3<core::GCRF, physics::Distance>& r1_vec,
        const math::Vector3<core::GCRF, physics::Distance>& r2_vec,
        time::TimeDuration dt,
        physics::GravitationalParameter mu =
            physics::GravitationalParameter::sun());

    /// Retrograde (clockwise) transfer velocity at r1.
    static math::Vector3<core::GCRF, physics::Velocity> solve_retrograde(
        const math::Vector3<core::GCRF, physics::Distance>& r1_vec,
        const math::Vector3<core::GCRF, physics::Distance>& r2_vec,
        time::TimeDuration dt,
        physics::GravitationalParameter mu =
            physics::GravitationalParameter::sun());

private:
    struct Transfer;
    static Geometry geometry_of(const Transfer& tr,
                                const Eigen::Vector3d& r1_au,
                                const Eigen::Vector3d& r2_au);

    static math::Vector3<core::GCRF, physics::Velocity> solve_transfer(
        const Transfer& transfer);
};

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_LAMBERT_SOLVER_HPP

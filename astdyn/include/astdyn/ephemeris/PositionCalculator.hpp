// PositionCalculator.hpp
// Utility class for fast computation of heliocentric position from orbital
// elements. Supports Keplerian elements expressed in either ecliptic or
// equatorial reference frames. The implementation is lightweight and
// header‑only for maximum performance.

#ifndef ASTDYN_EPHEMERIS_POSITIONCALCULATOR_HPP
#define ASTDYN_EPHEMERIS_POSITIONCALCULATOR_HPP

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/ephemeris/EphemerisConstants.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/core/units.hpp"
#include "astdyn/core/physics_types.hpp"
#include <Eigen/Dense>
#include <cmath>
#include <string>
#include <cassert>

namespace astdyn {
namespace ephemeris {

// Simple struct for Keplerian elements (mean values).
struct KeplerianElements {
    double a;  // semi‑major axis (AU or meters depending on context, using AU
               // here as it was)
    double e;  // eccentricity
    double i;  // inclination (rad)
    double Omega;          // longitude of ascending node (rad)
    double omega;          // argument of periapsis (rad)
    double M;              // mean anomaly at epoch (rad)
    time::EpochTDB epoch;  // epoch of elements
    // Optional: flag indicating whether the elements are expressed in the
    // equatorial J2000 frame. If false they are assumed to be ecliptic J2000.
    bool equatorial = false;
};

class PositionCalculator {
public:
    // Compute heliocentric position (m) at a given Epoch.
    static math::Vector3<core::GCRF, physics::Distance> computePosition(
        const KeplerianElements& elem, time::EpochTDB target_time,
        bool outputEquatorial = true) {
        const double M = propagated_mean_anomaly(elem, target_time);
        Eigen::Vector3d pos = orbit_position_au(elem, M);
        // The library works internally in the ecliptic frame.
        if (elem.equatorial) {
            auto R =
                coordinates::ReferenceFrame::j2000_to_ecliptic(target_time);
            pos = R * pos;  // convert equatorial -> ecliptic
        }
        if (outputEquatorial) {
            auto R =
                coordinates::ReferenceFrame::ecliptic_to_j2000(target_time);
            pos = R * pos;  // ecliptic -> equatorial
        }
        using namespace astdyn::constants;
        return math::Vector3<core::GCRF, physics::Distance>::from_si(
            pos.x() * AU, pos.y() * AU, pos.z() * AU);
    }

    /// Two-body mean anomaly at @p target_time, normalized to [0, 2 pi).
    /// elem.a is in AU; k is the Gaussian gravitational constant.
    static double propagated_mean_anomaly(const KeplerianElements& elem,
                                          time::EpochTDB target_time) {
        constexpr double k = constants::K_GAUSS;
        double a_au = elem.a;
        double n = k * std::sqrt(1.0 / (a_au * a_au * a_au));  // rad/day
        double dt = target_time.mjd() - elem.epoch.mjd();
        double M = elem.M + n * dt;  // propagate mean anomaly
        M = std::fmod(M, 2.0 * M_PI);
        if (M < 0) M += 2.0 * M_PI;
        return M;
    }

    /// Position [AU] in the frame of the elements at mean anomaly @p M.
    static Eigen::Vector3d orbit_position_au(const KeplerianElements& elem,
                                             double M) {
        // Solve Kepler's equation: M = E - e sin E
        double E = solveKepler(M, elem.e);
        double nu =
            2.0 * std::atan2(std::sqrt(1.0 + elem.e) * std::sin(E / 2.0),
                             std::sqrt(1.0 - elem.e) * std::cos(E / 2.0));
        double r = elem.a * (1.0 - elem.e * std::cos(E));
        // Position in orbital plane (PQW)
        double x_orb = r * std::cos(nu);
        double y_orb = r * std::sin(nu);
        return orbitalToInertial(x_orb, y_orb, elem);
    }

    // Compute position directly from a Cartesian state vector.
    static math::Vector3<core::GCRF, physics::Distance>
    computePositionFromState(const Eigen::VectorXd& state,
                             bool outputEquatorial = true) {
        // Ensure the state has at least 3 components.
        assert(state.size() >= SPACE_DIMENSIONS &&
               "State vector must contain at least 3 elements (x, y, z)");
        Eigen::Vector3d pos = state.head<SPACE_DIMENSIONS>();
        if (outputEquatorial) {
            auto R = coordinates::ReferenceFrame::
                ecliptic_to_j2000();  // Assume J2000 if no time context
            pos = R * pos;            // ecliptic -> equatorial
        }
        // Convert to meters (assuming input state was in AU)
        using namespace astdyn::constants;
        return math::Vector3<core::GCRF, physics::Distance>::from_si(
            pos.x() * AU, pos.y() * AU, pos.z() * AU);
    }

    // Newton‑Raphson solver for Kepler's equation.
    static double solveKepler(double M, double e) {
        // Initial guess
        double E = (e < KEPLER_HIGH_ECCENTRICITY) ? M : M_PI;
        for (int iter = 0; iter < KEPLER_NEWTON_ITERATIONS; ++iter) {
            double f = E - e * std::sin(E) - M;
            double fprime = 1.0 - e * std::cos(E);
            double delta = -f / fprime;
            E += delta;
            if (std::abs(delta) < KEPLER_NEWTON_TOLERANCE) break;
        }
        return E;
    }

    // Transform from orbital plane (PQW) to inertial (ecliptic) coordinates.
    static Eigen::Vector3d orbitalToInertial(double x_orb, double y_orb,
                                             const KeplerianElements& elem) {
        // Rotation matrices (3‑1‑3 sequence)
        double cosO = std::cos(elem.Omega);
        double sinO = std::sin(elem.Omega);
        double cosi = std::cos(elem.i);
        double sini = std::sin(elem.i);
        double cosw = std::cos(elem.omega);
        double sinw = std::sin(elem.omega);
        Eigen::Matrix3d R;
        R << cosO * cosw - sinO * sinw * cosi,
            -cosO * sinw - sinO * cosw * cosi, sinO * sini,
            sinO * cosw + cosO * sinw * cosi, -sinO * sinw + cosO * cosw * cosi,
            -cosO * sini, sinw * sini, cosw * sini, cosi;
        Eigen::Vector3d vec_orb(x_orb, y_orb, 0.0);
        return R * vec_orb;
    }
};

}  // namespace ephemeris
}  // namespace astdyn

#endif  // ASTDYN_EPHEMERIS_POSITIONCALCULATOR_HPP

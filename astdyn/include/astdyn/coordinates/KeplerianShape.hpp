/**
 * @file KeplerianShape.hpp
 * @brief Quantities derived from the Keplerian elements, shared through
 *        CRTP: the derived class provides the element getters.
 */
#ifndef ASTDYN_COORDINATES_KEPLERIAN_SHAPE_HPP
#define ASTDYN_COORDINATES_KEPLERIAN_SHAPE_HPP

#include <cmath>
#include <limits>

#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/KeplerAnomaly.hpp"
#include "astdyn/coordinates/KeplerianElementsConstants.hpp"

namespace astdyn::coordinates {

/** @brief Period and energy of the orbit, from the elements of Derived. */
template <typename Derived>
class KeplerianMotion {
public:
    /** @brief Orbital period [s]; infinite for open orbits. */
    double period() const {
        if (shape_e() >= 1.0 || shape_a() <= 0.0)
            return std::numeric_limits<double>::infinity();
        return 2.0 * constants::PI *
               std::sqrt(shape_a() * shape_a() * shape_a() / shape_mu());
    }

    /** @brief Mean motion n = sqrt(mu / a^3) [rad/s]. */
    double mean_motion() const {
        return std::sqrt(shape_mu() / (shape_a() * shape_a() * shape_a()));
    }

    /** @brief Specific orbital energy -mu / 2a [km^2/s^2]. */
    double specific_energy() const { return -shape_mu() / (2.0 * shape_a()); }

protected:
    const Derived& self() const { return static_cast<const Derived&>(*this); }
    double shape_a() const { return self().semi_major_axis(); }
    double shape_e() const { return self().eccentricity(); }
    double shape_mu() const { return self().mu(); }
};

/**
 * @brief Size, period, energy and anomalies of the orbit.
 */
template <typename Derived>
class KeplerianShape : public KeplerianMotion<Derived> {
protected:
    using KeplerianMotion<Derived>::self;
    using KeplerianMotion<Derived>::shape_a;
    using KeplerianMotion<Derived>::shape_e;

public:
    /** @brief Periapsis distance q = a(1 - e) [km]. */
    double periapsis_distance() const { return shape_a() * (1.0 - shape_e()); }

    /** @brief Apoapsis distance a(1 + e) [km]; infinite if e >= 1. */
    double apoapsis_distance() const {
        if (shape_e() >= 1.0) return std::numeric_limits<double>::infinity();
        return shape_a() * (1.0 + shape_e());
    }

    /** @brief Semi-latus rectum p = a(1 - e^2) [km]. */
    double semi_latus_rectum() const {
        return shape_a() * (1.0 - shape_e() * shape_e());
    }

    /** @brief Eccentric anomaly of the current mean anomaly [rad]. */
    double eccentric_anomaly() const {
        return KeplerAnomaly::mean_to_eccentric_anomaly(self().mean_anomaly(),
                                                        shape_e());
    }

    /** @brief True anomaly of the current mean anomaly [rad]. */
    double true_anomaly() const {
        return KeplerAnomaly::mean_to_true_anomaly(self().mean_anomaly(),
                                                   shape_e());
    }
};

/**
 * @brief Orbit regime: elliptic, parabolic, hyperbolic, circular,
 *        equatorial.
 */
template <typename Derived>
class KeplerianRegime {
public:
    /** @brief e < 1. */
    bool is_elliptic() const { return shape_e() < 1.0; }

    /** @brief |e - 1| below the parabolic tolerance. */
    bool is_parabolic() const {
        return std::abs(shape_e() - 1.0) < keplerian::PARABOLIC_TOLERANCE;
    }

    /** @brief e > 1. */
    bool is_hyperbolic() const { return shape_e() > 1.0; }

    /** @brief e below the tolerance. */
    bool is_circular(double tol = keplerian::CIRCULAR_TOLERANCE) const {
        return shape_e() < tol;
    }

    /** @brief Inclination within the tolerance of 0 or pi. */
    bool is_equatorial(double tol = keplerian::EQUATORIAL_TOLERANCE) const {
        const double i = self().inclination();
        return i < tol || std::abs(i - constants::PI) < tol;
    }

private:
    const Derived& self() const { return static_cast<const Derived&>(*this); }
    double shape_e() const { return self().eccentricity(); }
};

}  // namespace astdyn::coordinates

#endif  // ASTDYN_COORDINATES_KEPLERIAN_SHAPE_HPP

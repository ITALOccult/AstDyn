/**
 * @file CometaryElements.hpp
 * @brief Cometary orbital elements (perihelion-based representation)
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Cometary elements are particularly suited for:
 * - Parabolic orbits (e ≈ 1)
 * - Hyperbolic orbits (e > 1)
 * - Long-period comets
 * - Interstellar objects
 *
 * Elements:
 * - q: Perihelion distance [km]
 * - e: Eccentricity
 * - i: Inclination [rad]
 * - Ω: Right ascension of ascending node [rad]
 * - ω: Argument of periapsis [rad]
 * - T: Time of perihelion passage [JD or MJD]
 *
 * Reference: Murray & Dermott, "Solar System Dynamics"
 */

#ifndef ASTDYN_COORDINATES_COMETARYELEMENTS_HPP
#define ASTDYN_COORDINATES_COMETARYELEMENTS_HPP

#include <cmath>
#include <limits>
#include <string>

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/coordinates/CartesianState.hpp"
#include "astdyn/coordinates/CometaryElementsConstants.hpp"
#include "astdyn/coordinates/KeplerianElements.hpp"

namespace astdyn {
namespace coordinates {

/**
 * @brief The six cometary elements and the gravitational parameter
 *        (q [km], e, i, Ω, ω [rad], T [JD or MJD], mu [km³/s²]).
 */
struct CometaryElementValues {
    double q;
    double e;
    double i;
    double Omega;
    double omega;
    double T;
    double mu = constants::GM_SUN;
};

/** @brief Owner of the values of a set of cometary elements. */
class CometaryRecord {
public:
    /** @brief Parabolic comet with perihelion at 1 AU. */
    CometaryRecord() : values_{constants::AU, 1.0, 0.0, 0.0, 0.0, 0.0} {}

    /** @brief Elements as given. */
    explicit CometaryRecord(const CometaryElementValues& values)
        : values_(values) {}
    /** @brief Gravitational parameter [km³/s²]. */
    double mu() const { return values_.mu; }
    /** @brief All the elements at once. */
    const CometaryElementValues& values() const { return values_; }

protected:
    CometaryElementValues values_;
};

/**
 * @brief Read access to the stored elements.
 */
class CometaryValues : public CometaryRecord {
public:
    using CometaryRecord::CometaryRecord;

    /** @brief Perihelion distance [km]. */
    double perihelion_distance() const { return values_.q; }
    /** @brief Eccentricity. */
    double eccentricity() const { return values_.e; }
    /** @brief Inclination [rad]. */
    double inclination() const { return values_.i; }
    /** @brief Right ascension of the ascending node [rad]. */
    double RAAN() const { return values_.Omega; }
    /** @brief Argument of periapsis [rad]. */
    double argument_of_periapsis() const { return values_.omega; }
    /** @brief Time of perihelion passage [JD or MJD]. */
    double time_of_perihelion() const { return values_.T; }
};

/**
 * @brief Write access to the stored elements.
 */
class CometarySetters : public CometaryValues {
public:
    using CometaryValues::CometaryValues;

    /** @brief Set the perihelion distance [km]. */
    void set_perihelion_distance(double q) { values_.q = q; }
    /** @brief Set the eccentricity. */
    void set_eccentricity(double e) { values_.e = e; }
    /** @brief Set the inclination [rad]. */
    void set_inclination(double i) { values_.i = i; }
    /** @brief Set the right ascension of the ascending node [rad]. */
    void set_RAAN(double Omega) { values_.Omega = Omega; }
    /** @brief Set the argument of periapsis [rad]. */
    void set_argument_of_periapsis(double omega) { values_.omega = omega; }
    /** @brief Set the time of perihelion passage [JD or MJD]. */
    void set_time_of_perihelion(double T) { values_.T = T; }
    /** @brief Set the gravitational parameter [km³/s²]. */
    void set_mu(double mu) { values_.mu = mu; }
};

/**
 * @brief Orbit regime: elliptic, parabolic, hyperbolic, circular, bound.
 */
class CometaryRegime : public CometarySetters {
public:
    using CometarySetters::CometarySetters;

    /** @brief e < 1. */
    bool is_elliptic() const { return values_.e < 1.0; }

    /** @brief |e - 1| below the tolerance. */
    bool is_parabolic(double tol = cometary::PARABOLIC_TOLERANCE) const {
        return std::abs(values_.e - 1.0) < tol;
    }

    /** @brief e > 1. */
    bool is_hyperbolic() const { return values_.e > 1.0; }

    /** @brief e below the tolerance. */
    bool is_circular(double tol = cometary::CIRCULAR_TOLERANCE) const {
        return values_.e < tol;
    }

    /** @brief Bound (elliptic) orbit. */
    bool is_bound() const { return is_elliptic(); }

    /** @brief Parabolic or hyperbolic orbit (e >= 1). */
    bool is_unbound() const { return values_.e >= 1.0; }
};

/**
 * @brief Size and period of the orbit.
 */
class CometaryShape : public CometaryRegime {
public:
    using CometaryRegime::CometaryRegime;

    /** @brief a = q / (1 - e) [km]; infinite for e ≈ 1, negative if e > 1. */
    double semi_major_axis() const {
        if (std::abs(values_.e - 1.0) < cometary::INFINITE_AXIS_TOLERANCE)
            return std::numeric_limits<double>::infinity();
        return values_.q / (1.0 - values_.e);
    }

    /** @brief Aphelion distance [km]; infinite for open orbits. */
    double aphelion_distance() const {
        if (values_.e >= 1.0) return std::numeric_limits<double>::infinity();
        return values_.q * (1.0 + values_.e) / (1.0 - values_.e);
    }

    /** @brief Orbital period [s]; infinite for open orbits. */
    double period() const {
        if (values_.e >= 1.0) return std::numeric_limits<double>::infinity();
        double a = semi_major_axis();
        return 2.0 * constants::PI * std::sqrt(a * a * a / values_.mu);
    }

    /** @brief Semi-latus rectum p = q(1 + e) [km]. */
    double semi_latus_rectum() const { return values_.q * (1.0 + values_.e); }

    /** @brief Mean motion [rad/s]; zero for open orbits. */
    double mean_motion() const {
        if (values_.e >= 1.0) return 0.0;
        double a = semi_major_axis();
        return std::sqrt(values_.mu / (a * a * a));
    }
};

/** @brief Position along the orbit at a given time. */
class CometaryMotion : public CometaryShape {
public:
    /** @brief Parabolic comet with perihelion at 1 AU. */
    CometaryMotion() = default;

    /** @brief Elements as given. */
    explicit CometaryMotion(const CometaryElementValues& values)
        : CometaryShape(values) {}

    /**
     * @brief Mean anomaly at time t [rad] (t in the units of T, days).
     *
     * Hyperbolic orbits give the hyperbolic mean anomaly; parabolic ones
     * Barker's parameter W = (3/2) Δt sqrt(μ / 2q³).
     */
    double mean_anomaly_at_time(double t) const;

    /** @brief Keplerian elements at time t. */
    KeplerianElements to_keplerian(double t) const;

    /** @brief True anomaly at time t [rad], for every regime. */
    double true_anomaly_at_time(double t) const;
};

/**
 * @brief Cometary orbital elements (perihelion-based): well defined for
 *        every eccentricity, as in the Minor Planet Center catalogs.
 */
class CometaryElements : public CometaryMotion {
public:
    using CometaryMotion::CometaryMotion;

    /** @brief Cometary elements of Keplerian ones, perihelion at T. */
    static CometaryElements from_keplerian(const KeplerianElements& kep,
                                           double T);

    /**
     * @brief Cartesian state at time t; elliptic orbits go through the
     *        Keplerian elements, open ones through the true anomaly.
     */
    CartesianState to_cartesian(double t) const;

    /** @brief Cometary elements of a Cartesian state, perihelion at T. */
    static CometaryElements from_cartesian(const CartesianState& state,
                                           double T) {
        return from_keplerian(KeplerianElements::from_cartesian(state), T);
    }

    /** @brief Human-readable listing of the elements. */
    std::string to_string() const;
};

}  // namespace coordinates
}  // namespace astdyn

#endif  // ASTDYN_COORDINATES_COMETARYELEMENTS_HPP

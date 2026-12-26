/**
 * @file KeplerianElements.hpp
 * @brief Keplerian orbital elements representation
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Classical Keplerian orbital elements: a, e, i, Ω, ω, M (or ν, E).
 * Includes conversions to/from Cartesian coordinates.
 */

#ifndef ASTDYN_COORDINATES_KEPLERIANELEMENTS_HPP
#define ASTDYN_COORDINATES_KEPLERIANELEMENTS_HPP

#include <cmath>
#include <sstream>
#include <string>

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/coordinates/CartesianState.hpp"
#include "astdyn/coordinates/KeplerAnomaly.hpp"
#include "astdyn/coordinates/KeplerianShape.hpp"

namespace astdyn {
namespace coordinates {

/**
 * @brief The six classical elements and the gravitational parameter.
 *
 * - a: Semi-major axis [km]
 * - e: Eccentricity [dimensionless]
 * - i: Inclination [rad]
 * - Omega: Right ascension of the ascending node [rad]
 * - omega: Argument of periapsis [rad]
 * - M: Mean anomaly [rad]
 * - mu: Gravitational parameter [km³/s²]
 */
struct KeplerianElementValues {
    double a;
    double e;
    double i;
    double Omega;
    double omega;
    double M;
    double mu = constants::GM_SUN;
};

/** @brief Owner of the values of a set of Keplerian elements. */
class KeplerianRecord {
public:
    /** @brief Elements of a circular equatorial orbit at 1 AU. */
    KeplerianRecord() : values_{constants::AU, 0.0, 0.0, 0.0, 0.0, 0.0} {}

    /** @brief Elements as given. */
    explicit KeplerianRecord(const KeplerianElementValues& values)
        : values_(values) {}
    /** @brief Gravitational parameter [km³/s²]. */
    double mu() const { return values_.mu; }
    /** @brief All the elements at once. */
    const KeplerianElementValues& values() const { return values_; }

protected:
    KeplerianElementValues values_;
};

/**
 * @brief Read access to the stored elements.
 */
class KeplerianValues : public KeplerianRecord {
public:
    using KeplerianRecord::KeplerianRecord;

    /** @brief Semi-major axis [km]. */
    double semi_major_axis() const { return values_.a; }
    /** @brief Eccentricity. */
    double eccentricity() const { return values_.e; }
    /** @brief Inclination [rad]. */
    double inclination() const { return values_.i; }
    /** @brief Right ascension of the ascending node [rad]. */
    double RAAN() const { return values_.Omega; }
    /** @brief Argument of periapsis [rad]. */
    double argument_of_periapsis() const { return values_.omega; }
    /** @brief Mean anomaly [rad]. */
    double mean_anomaly() const { return values_.M; }
};

/**
 * @brief Write access to the stored elements.
 */
class KeplerianSetters : public KeplerianValues {
public:
    using KeplerianValues::KeplerianValues;

    /** @brief Set the semi-major axis [km]. */
    void set_semi_major_axis(double a) { values_.a = a; }
    /** @brief Set the eccentricity. */
    void set_eccentricity(double e) { values_.e = e; }
    /** @brief Set the inclination [rad]. */
    void set_inclination(double i) { values_.i = i; }
    /** @brief Set the right ascension of the ascending node [rad]. */
    void set_RAAN(double Omega) { values_.Omega = Omega; }
    /** @brief Set the argument of periapsis [rad]. */
    void set_argument_of_periapsis(double omega) { values_.omega = omega; }
    /** @brief Set the mean anomaly [rad]. */
    void set_mean_anomaly(double M) { values_.M = M; }
    /** @brief Set the gravitational parameter [km³/s²]. */
    void set_mu(double mu) { values_.mu = mu; }
};

/**
 * @brief Classical Keplerian orbital elements with their conversions to
 *        and from Cartesian states and the Jacobians of those conversions.
 */
class KeplerianElements : public KeplerianSetters,
                          public KeplerianShape<KeplerianElements>,
                          public KeplerianRegime<KeplerianElements>,
                          public KeplerAnomaly {
public:
    /** @brief Circular equatorial orbit at 1 AU around the Sun. */
    KeplerianElements() = default;

    /** @brief Elements as given. */
    explicit KeplerianElements(const KeplerianElementValues& values)
        : KeplerianSetters(values) {}

    /** @brief Cartesian state of the elements (Vallado). */
    CartesianState to_cartesian() const;

    /** @brief Elements of a Cartesian state (Vallado). */
    static KeplerianElements from_cartesian(const CartesianState& state);

    /** @brief ∂(r,v)/∂(a,e,i,Ω,ω,M) by finite differences. */
    Matrix6d jacobian_to_cartesian() const;

    /** @brief ∂(a,e,i,Ω,ω,M)/∂(r,v) by finite differences. */
    static Matrix6d jacobian_from_cartesian(const CartesianState& state);

    /** @brief Human-readable listing of the elements. */
    std::string to_string() const {
        std::ostringstream oss;
        oss << "KeplerianElements:\n"
            << "  a [km]: " << values_.a << "\n"
            << "  e: " << values_.e << "\n"
            << "  i [deg]: " << values_.i * constants::RAD_TO_DEG << "\n"
            << "  Ω [deg]: " << values_.Omega * constants::RAD_TO_DEG << "\n"
            << "  ω [deg]: " << values_.omega * constants::RAD_TO_DEG << "\n"
            << "  M [deg]: " << values_.M * constants::RAD_TO_DEG << "\n"
            << "  Period [days]: " << period() / constants::DAY << "\n"
            << "  q [km]: " << periapsis_distance();
        return oss.str();
    }
};

}  // namespace coordinates
}  // namespace astdyn

#endif  // ASTDYN_COORDINATES_KEPLERIANELEMENTS_HPP

/**
 * @file EquinoctialElements.hpp
 * @brief Equinoctial orbital elements (non-singular representation)
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Equinoctial elements avoid singularities for circular and equatorial orbits.
 * Particularly useful for low eccentricity/inclination orbits and perturbation
 * theory.
 *
 * Elements:
 * - a: Semi-major axis [km]
 * - h = e·sin(ω + Ω): eccentricity x-component
 * - k = e·cos(ω + Ω): eccentricity y-component
 * - p = tan(i/2)·sin(Ω): inclination x-component
 * - q = tan(i/2)·cos(Ω): inclination y-component
 * - λ = M + ω + Ω: mean longitude [rad]
 *
 * Reference: Battin, "An Introduction to the Mathematics and Methods of
 * Astrodynamics"
 */

#ifndef ASTDYN_COORDINATES_EQUINOCTIALELEMENTS_HPP
#define ASTDYN_COORDINATES_EQUINOCTIALELEMENTS_HPP

#include <cmath>
#include <limits>
#include <sstream>
#include <string>

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/coordinates/CartesianState.hpp"
#include "astdyn/coordinates/EquinoctialElementsConstants.hpp"
#include "astdyn/coordinates/KeplerianElements.hpp"

namespace astdyn {
namespace coordinates {

/**
 * @brief The six equinoctial elements and the gravitational parameter
 *        (a [km], h, k, p, q, λ [rad], mu [km³/s²]).
 */
struct EquinoctialElementValues {
    double a;
    double h;
    double k;
    double p;
    double q;
    double lambda;
    double mu = constants::GM_SUN;
};

/** @brief Owner of the values of a set of equinoctial elements. */
class EquinoctialRecord {
public:
    /** @brief Elements of a circular equatorial orbit at 1 AU. */
    EquinoctialRecord() : values_{constants::AU, 0.0, 0.0, 0.0, 0.0, 0.0} {}

    /** @brief Elements as given. */
    explicit EquinoctialRecord(const EquinoctialElementValues& values)
        : values_(values) {}
    /** @brief Gravitational parameter [km³/s²]. */
    double mu() const { return values_.mu; }
    /** @brief All the elements at once. */
    const EquinoctialElementValues& values() const { return values_; }

protected:
    EquinoctialElementValues values_;
};

/**
 * @brief Read access to the stored elements.
 */
class EquinoctialValues : public EquinoctialRecord {
public:
    using EquinoctialRecord::EquinoctialRecord;

    /** @brief Semi-major axis [km]. */
    double semi_major_axis() const { return values_.a; }
    /** @brief h = e·sin(ω + Ω). */
    double h() const { return values_.h; }
    /** @brief k = e·cos(ω + Ω). */
    double k() const { return values_.k; }
    /** @brief p = tan(i/2)·sin(Ω). */
    double p() const { return values_.p; }
    /** @brief q = tan(i/2)·cos(Ω). */
    double q() const { return values_.q; }
    /** @brief Mean longitude λ [rad]. */
    double mean_longitude() const { return values_.lambda; }
};

/**
 * @brief Write access to the stored elements.
 */
class EquinoctialSetters : public EquinoctialValues {
public:
    using EquinoctialValues::EquinoctialValues;

    /** @brief Set the semi-major axis [km]. */
    void set_semi_major_axis(double a) { values_.a = a; }
    /** @brief Set h. */
    void set_h(double h) { values_.h = h; }
    /** @brief Set k. */
    void set_k(double k) { values_.k = k; }
    /** @brief Set p. */
    void set_p(double p) { values_.p = p; }
    /** @brief Set q. */
    void set_q(double q) { values_.q = q; }
    /** @brief Set the mean longitude [rad]. */
    void set_mean_longitude(double lambda) { values_.lambda = lambda; }
    /** @brief Set the gravitational parameter [km³/s²]. */
    void set_mu(double mu) { values_.mu = mu; }
};

/**
 * @brief Classical elements recovered from the equinoctial ones.
 */
class EquinoctialAngles : public EquinoctialSetters {
public:
    using EquinoctialSetters::EquinoctialSetters;

    /** @brief e = sqrt(h² + k²). */
    double eccentricity() const {
        return std::sqrt(values_.h * values_.h + values_.k * values_.k);
    }

    /** @brief i = 2 atan(sqrt(p² + q²)) [rad]. */
    double inclination() const {
        double s = std::sqrt(values_.p * values_.p + values_.q * values_.q);
        return 2.0 * std::atan(s);
    }

    /** @brief Ω = atan2(p, q) [rad]. */
    double RAAN() const { return std::atan2(values_.p, values_.q); }

    /** @brief ϖ = ω + Ω = atan2(h, k) [rad]. */
    double longitude_of_periapsis() const {
        return std::atan2(values_.h, values_.k);
    }

    /** @brief ω = ϖ - Ω [rad]. */
    double argument_of_periapsis() const {
        return longitude_of_periapsis() - RAAN();
    }

    /** @brief M = λ - ϖ [rad]. */
    double mean_anomaly() const {
        return values_.lambda - longitude_of_periapsis();
    }
};

/**
 * @brief Size and regime of the orbit.
 */
class EquinoctialShape : public EquinoctialAngles {
public:
    using EquinoctialAngles::EquinoctialAngles;

    /** @brief Orbital period [s]; infinite when a <= 0. */
    double period() const {
        const double a = values_.a;
        if (a <= 0.0) return std::numeric_limits<double>::infinity();
        return 2.0 * constants::PI * std::sqrt(a * a * a / values_.mu);
    }

    /** @brief Periapsis distance q = a(1 - e) [km]. */
    double periapsis_distance() const {
        return values_.a * (1.0 - eccentricity());
    }

    /** @brief e below the tolerance. */
    bool is_circular(double tol = equinoctial::CIRCULAR_TOLERANCE) const {
        return eccentricity() < tol;
    }

    /** @brief i below the tolerance. */
    bool is_equatorial(double tol = equinoctial::EQUATORIAL_TOLERANCE) const {
        return inclination() < tol;
    }

    /** @brief e < 1. */
    bool is_elliptic() const { return eccentricity() < 1.0; }
};

/** @brief Conversions towards Keplerian elements and Cartesian state. */
class EquinoctialConversions : public EquinoctialShape {
public:
    /** @brief Circular equatorial orbit at 1 AU around the Sun. */
    EquinoctialConversions() = default;

    /** @brief Elements as given. */
    explicit EquinoctialConversions(const EquinoctialElementValues& values)
        : EquinoctialShape(values) {}

    /** @brief Classical elements, angles in [0, 2π). */
    KeplerianElements to_keplerian() const;

    /** @brief Cartesian state, through the Keplerian elements. */
    CartesianState to_cartesian() const {
        return to_keplerian().to_cartesian();
    }

    /**
     * @brief ∂(r,v)/∂(a,h,k,p,q,λ) by central differences; non-singular
     *        for e = 0 and i = 0.
     */
    Matrix6d jacobian_to_cartesian() const;
};

/**
 * @brief Equinoctial orbital elements (non-singular): no singularity for
 *        circular (e = 0) or equatorial (i = 0) orbits.
 */
class EquinoctialElements : public EquinoctialConversions {
public:
    using EquinoctialConversions::EquinoctialConversions;

    /** @brief Equinoctial elements of classical ones. */
    static EquinoctialElements from_keplerian(const KeplerianElements& kep);

    /** @brief Equinoctial elements of a Cartesian state. */
    static EquinoctialElements from_cartesian(const CartesianState& state) {
        return from_keplerian(KeplerianElements::from_cartesian(state));
    }

    /** @brief Human-readable listing of the elements. */
    std::string to_string() const {
        std::ostringstream oss;
        oss << "EquinoctialElements:\n"
            << "  a [km]: " << values_.a << "\n"
            << "  h: " << values_.h << "\n"
            << "  k: " << values_.k << "\n"
            << "  p: " << values_.p << "\n"
            << "  q: " << values_.q << "\n"
            << "  λ [deg]: " << values_.lambda * constants::RAD_TO_DEG << "\n"
            << "  Derived:\n"
            << "    e: " << eccentricity() << "\n"
            << "    i [deg]: " << inclination() * constants::RAD_TO_DEG << "\n"
            << "    Ω [deg]: " << RAAN() * constants::RAD_TO_DEG;
        return oss.str();
    }
};

}  // namespace coordinates
}  // namespace astdyn

#endif  // ASTDYN_COORDINATES_EQUINOCTIALELEMENTS_HPP

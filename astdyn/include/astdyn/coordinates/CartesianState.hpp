/**
 * @file CartesianState.hpp
 * @brief Cartesian state representation (position and velocity)
 * @author ITALOccult AstDyn Team
 * @date 2025-11-23
 *
 * Represents orbital state in Cartesian coordinates (r, v).
 * Provides utilities for computing orbital properties and conversions.
 */

#ifndef ASTDYN_COORDINATES_CARTESIANSTATE_HPP
#define ASTDYN_COORDINATES_CARTESIANSTATE_HPP

#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <string>

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/core/units.hpp"
#include "astdyn/coordinates/CartesianStateConstants.hpp"
#include "astdyn/math/frame_algebra.hpp"

namespace astdyn {
namespace coordinates {

/** @brief Position, velocity and gravitational parameter of a state. */
class CartesianVectors {
public:
    /** @brief Zero state around the Sun. */
    CartesianVectors()
        : position_(Vector3d::Zero()),
          velocity_(Vector3d::Zero()),
          mu_(constants::GM_SUN) {}

    /**
     * @brief Construct from position [km] and velocity [km/s]; mu in
     *        km^3/s^2 (default: Sun).
     */
    CartesianVectors(const Vector3d& position, const Vector3d& velocity,
                     double mu = constants::GM_SUN)
        : position_(position), velocity_(velocity), mu_(mu) {}

    /** @brief Construct from strong-typed vectors. */
    template <typename Frame, typename Unit1, typename Unit2>
    CartesianVectors(const math::Vector3<Frame, Unit1>& pos,
                     const math::Vector3<Frame, Unit2>& vel,
                     double mu = constants::GM_SUN)
        : position_(pos.to_eigen_si()), velocity_(vel.to_eigen_si()), mu_(mu) {}

    /** @brief Construct from the 6D vector [rx, ry, rz, vx, vy, vz]. */
    explicit CartesianVectors(const Vector6d& state,
                              double mu = constants::GM_SUN)
        : position_(state.head<SPACE_DIMENSIONS>()),
          velocity_(state.tail<SPACE_DIMENSIONS>()),
          mu_(mu) {}

    /** @brief Position vector [km]. */
    const Vector3d& position() const { return position_; }

    /** @brief Velocity vector [km/s]. */
    const Vector3d& velocity() const { return velocity_; }

    /** @brief Gravitational parameter [km^3/s^2]. */
    double mu() const { return mu_; }

protected:
    Vector3d position_;  ///< Position vector [km]
    Vector3d velocity_;  ///< Velocity vector [km/s]
    double mu_;          ///< Gravitational parameter [km³/s²]
};

/**
 * @brief Stored position, velocity and gravitational parameter, with read
 *        access.
 */
class CartesianValues : public CartesianVectors {
public:
    using CartesianVectors::CartesianVectors;

    /** @brief Position as a strong-typed vector. */
    template <typename Frame = core::GCRF, typename Unit = core::Meter>
    math::Vector3<Frame, Unit> position_strong() const {
        return math::Vector3<Frame, Unit>::from_si(position_.x(), position_.y(),
                                                   position_.z());
    }

    /** @brief Velocity as a strong-typed vector. */
    template <typename Frame = core::GCRF, typename Unit = core::Meter>
    math::Vector3<Frame, Unit> velocity_strong() const {
        return math::Vector3<Frame, Unit>::from_si(velocity_.x(), velocity_.y(),
                                                   velocity_.z());
    }

    /** @brief 6D vector [rx, ry, rz, vx, vy, vz]. */
    Vector6d state_vector() const {
        Vector6d state;
        state << position_, velocity_;
        return state;
    }
};

/**
 * @brief Write access and unit scaling.
 */
class CartesianSetters : public CartesianValues {
public:
    using CartesianValues::CartesianValues;

    /** @brief Set the position [km]. */
    void set_position(const Vector3d& pos) { position_ = pos; }
    /** @brief Set the velocity [km/s]. */
    void set_velocity(const Vector3d& vel) { velocity_ = vel; }
    /** @brief Set the gravitational parameter [km^3/s^2]. */
    void set_mu(double mu) { mu_ = mu; }
    /** @brief Multiply the position by a unit conversion factor. */
    void convert_position_units(double factor) { position_ *= factor; }
    /** @brief Multiply the velocity by a unit conversion factor. */
    void convert_velocity_units(double factor) { velocity_ *= factor; }
};

/** @brief Speed, angular momentum and energy of the motion. */
class CartesianMotion : public CartesianSetters {
public:
    using CartesianSetters::CartesianSetters;

    /** @brief Distance from the origin [km]. */
    double radius() const { return position_.norm(); }

    /** @brief Speed [km/s]. */
    double speed() const { return velocity_.norm(); }

    /** @brief Specific angular momentum h = r × v [km^2/s]. */
    Vector3d angular_momentum() const { return position_.cross(velocity_); }

    /** @brief |h| [km^2/s]. */
    double angular_momentum_magnitude() const {
        return angular_momentum().norm();
    }

    /** @brief Specific energy v²/2 - mu/r [km^2/s^2]. */
    double specific_energy() const {
        double v2 = velocity_.squaredNorm();
        double r = radius();
        return v2 / 2.0 - mu_ / r;
    }

    /** @brief Semi-major axis [km]; infinite for a parabola. */
    double semi_major_axis() const {
        double energy = specific_energy();
        if (std::abs(energy) < cartesian::PARABOLIC_ENERGY)
            return std::numeric_limits<double>::infinity();
        return -mu_ / (2.0 * energy);
    }
};

/**
 * @brief Osculating orbit quantities of the state.
 */
class CartesianOrbit : public CartesianMotion {
public:
    using CartesianMotion::CartesianMotion;

    /** @brief Eccentricity vector (v × h)/mu - r̂. */
    Vector3d eccentricity_vector() const {
        Vector3d h = angular_momentum();
        Vector3d r_hat = position_.normalized();
        return velocity_.cross(h) / mu_ - r_hat;
    }

    /** @brief Eccentricity. */
    double eccentricity() const { return eccentricity_vector().norm(); }

    /** @brief Inclination [rad]; zero for a rectilinear orbit. */
    double inclination() const {
        Vector3d h = angular_momentum();
        double h_mag = h.norm();
        if (h_mag < cartesian::RECTILINEAR_MOMENTUM) return 0.0;
        return std::acos(h.z() / h_mag);
    }

    /** @brief Node vector ẑ × h. */
    Vector3d node_vector() const {
        Vector3d z_axis(0, 0, 1);
        return z_axis.cross(angular_momentum());
    }
};

/**
 * @brief Orbit regime: elliptic, parabolic, hyperbolic, circular,
 *        equatorial.
 */
class CartesianRegime : public CartesianOrbit {
public:
    using CartesianOrbit::CartesianOrbit;

    /** @brief e < 1 and negative energy. */
    bool is_elliptic() const {
        return eccentricity() < 1.0 && specific_energy() < 0.0;
    }

    /** @brief e ≈ 1 and energy ≈ 0. */
    bool is_parabolic() const {
        double e = eccentricity();
        double energy = specific_energy();
        return std::abs(e - 1.0) < cartesian::PARABOLIC_TOLERANCE &&
               std::abs(energy) < cartesian::PARABOLIC_TOLERANCE;
    }

    /** @brief e > 1 and positive energy. */
    bool is_hyperbolic() const {
        return eccentricity() > 1.0 && specific_energy() > 0.0;
    }

    /** @brief e below the tolerance. */
    bool is_circular(double tolerance = cartesian::CIRCULAR_TOLERANCE) const {
        return eccentricity() < tolerance;
    }

    /** @brief Inclination within the tolerance of 0 or pi. */
    bool is_equatorial(
        double tolerance = cartesian::EQUATORIAL_TOLERANCE) const {
        double i = inclination();
        return i < tolerance || std::abs(i - constants::PI) < tolerance;
    }
};

/**
 * @brief Cartesian state vector (position and velocity)
 *
 * Represents the state of an object in 3D Cartesian coordinates.
 * Position in km, velocity in km/s (default units).
 */
class CartesianState : public CartesianRegime {
public:
    using CartesianRegime::CartesianRegime;

    /** @brief Same state in AU and AU/day (mu rescaled accordingly). */
    CartesianState to_AU_per_day() const {
        CartesianState result = *this;
        result.convert_position_units(1.0 / constants::AU);  // km → AU
        result.convert_velocity_units(constants::DAY /
                                      constants::AU);  // km/s → AU/day
        result.set_mu(mu_ * std::pow(constants::DAY / constants::AU, 2) /
                      constants::AU);  // μ adjustment
        return result;
    }

    /** @brief Same state in km and km/s (inverse of to_AU_per_day). */
    CartesianState to_km_per_s() const {
        CartesianState result = *this;
        result.convert_position_units(constants::AU);  // AU → km
        result.convert_velocity_units(constants::AU /
                                      constants::DAY);  // AU/day → km/s
        result.set_mu(mu_ * constants::AU /
                      std::pow(constants::DAY / constants::AU, 2));
        return result;
    }

    /** @brief Approximate equality (see cartesian::EQUALITY_TOLERANCE). */
    bool operator==(const CartesianState& other) const {
        using cartesian::EQUALITY_TOLERANCE;
        return position_.isApprox(other.position_, EQUALITY_TOLERANCE) &&
               velocity_.isApprox(other.velocity_, EQUALITY_TOLERANCE) &&
               std::abs(mu_ - other.mu_) < EQUALITY_TOLERANCE;
    }

    /** @brief Negation of operator==. */
    bool operator!=(const CartesianState& other) const {
        return !(*this == other);
    }

    /** @brief Human-readable listing of the state. */
    std::string to_string() const {
        std::ostringstream oss;
        oss << "CartesianState:\n"
            << "  Position [km]: [" << position_.transpose() << "]\n"
            << "  Velocity [km/s]: [" << velocity_.transpose() << "]\n"
            << "  μ [km³/s²]: " << mu_ << "\n"
            << "  |r| [km]: " << radius() << "\n"
            << "  |v| [km/s]: " << speed() << "\n"
            << "  a [km]: " << semi_major_axis() << "\n"
            << "  e: " << eccentricity() << "\n"
            << "  i [deg]: " << inclination() * constants::RAD_TO_DEG;
        return oss.str();
    }
};

/** @brief State of state1 relative to state2 (mu of state1). */
inline CartesianState relative_state(const CartesianState& state1,
                                     const CartesianState& state2) {
    return CartesianState(state1.position() - state2.position(),
                          state1.velocity() - state2.velocity(), state1.mu());
}

/** @brief Distance between the two positions [km]. */
inline double distance(const CartesianState& state1,
                       const CartesianState& state2) {
    return (state1.position() - state2.position()).norm();
}

/** @brief Magnitude of the relative velocity [km/s]. */
inline double relative_velocity(const CartesianState& state1,
                                const CartesianState& state2) {
    return (state1.velocity() - state2.velocity()).norm();
}

}  // namespace coordinates
}  // namespace astdyn

#endif  // ASTDYN_COORDINATES_CARTESIANSTATE_HPP

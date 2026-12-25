#ifndef ASTDYN_CORE_PHYSICS_STATE_HPP
#define ASTDYN_CORE_PHYSICS_STATE_HPP

#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/physics_types.hpp"
#include "astdyn/core/Types.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/astrometry/sky_types.hpp"

namespace astdyn::physics {

/**
 * @brief Cartesian position (m) and velocity (m/s) components, as read
 * from files or untyped vectors.
 */
struct CartesianComponentsSi {
    double x_m;
    double y_m;
    double z_m;
    double vx_m_s;
    double vy_m_s;
    double vz_m_s;
};

/** @brief Epoch, position, velocity and gravitational parameter. */
template <typename Frame>
struct CartesianStateVectors {
    time::EpochTDB epoch;
    math::Vector3<Frame, Distance> position;
    math::Vector3<Frame, Velocity> velocity;
    GravitationalParameter gm = GravitationalParameter::sun();

    CartesianStateVectors() = default;

    CartesianStateVectors(time::EpochTDB t, math::Vector3<Frame, Distance> p,
                          math::Vector3<Frame, Velocity> v,
                          GravitationalParameter g)
        : epoch(t), position(p), velocity(v), gm(g) {}

    // Convert to un-typed Eigen state vector (r, v) in SI
    [[nodiscard]] Vector6d to_eigen_si() const {
        Vector6d state;
        state << position.x_si(), position.y_si(), position.z_si(),
            velocity.x_si(), velocity.y_si(), velocity.z_si();
        return state;
    }

    // Convert to un-typed Eigen state vector (r, v) in AU / AU/day
    [[nodiscard]] Vector6d to_eigen_au_aud() const {
        Vector6d state;
        state << Distance::from_si(position.x_si()).to_au(),
            Distance::from_si(position.y_si()).to_au(),
            Distance::from_si(position.z_si()).to_au(),
            Velocity::from_si(velocity.x_si()).to_au_d(),
            Velocity::from_si(velocity.y_si()).to_au_d(),
            Velocity::from_si(velocity.z_si()).to_au_d();
        return state;
    }
};

/**
 * @brief Strongly-typed Cartesian State Vector
 *
 * Enforces correct frame and units for position (Distance),
 * velocity (Velocity), and gravitational parameter.
 * Used for interfacing with ephemeris, propagators, etc.
 */
template <typename Frame>
struct CartesianStateTyped : public CartesianStateVectors<Frame> {
    using CartesianStateVectors<Frame>::CartesianStateVectors;

public:
    using CartesianStateVectors<Frame>::epoch;
    using CartesianStateVectors<Frame>::position;
    using CartesianStateVectors<Frame>::velocity;
    using CartesianStateVectors<Frame>::gm;

    /** @brief State from SI components (m, m/s) in this frame. */
    [[nodiscard]] static CartesianStateTyped from_si(
        time::EpochTDB t, const CartesianComponentsSi& components,
        GravitationalParameter g = GravitationalParameter::sun()) {
        return CartesianStateTyped(
            t,
            math::Vector3<Frame, Distance>::from_si(
                components.x_m, components.y_m, components.z_m),
            math::Vector3<Frame, Velocity>::from_si(
                components.vx_m_s, components.vy_m_s, components.vz_m_s),
            g);
    }

    [[nodiscard]] static CartesianStateTyped from_si(
        time::EpochTDB t, const math::Vector3<Frame, Distance>& p,
        const math::Vector3<Frame, Velocity>& v,
        GravitationalParameter g = GravitationalParameter::sun()) {
        return CartesianStateTyped(t, p, v, g);
    }

    // Factory method for AU/day
    [[nodiscard]] static CartesianStateTyped from_au_aud(
        time::EpochTDB t, const Eigen::VectorXd& y,
        GravitationalParameter g = GravitationalParameter::sun()) {
        return CartesianStateTyped(
            t,
            math::Vector3<Frame, Distance>::from_si(
                Distance::from_au(y[0]).to_m(), Distance::from_au(y[1]).to_m(),
                Distance::from_au(y[2]).to_m()),
            math::Vector3<Frame, Velocity>::from_si(
                Velocity::from_au_d(y[SPACE_DIMENSIONS]).to_ms(),
                Velocity::from_au_d(y[SPACE_DIMENSIONS + 1]).to_ms(),
                Velocity::from_au_d(y[SPACE_DIMENSIONS + 2]).to_ms()),
            g);
    }

    /**
     * @brief Transform this state to a DIFFERENT reference frame.
     * Implementation is in ReferenceFrame.hpp to avoid circular dependencies.
     */
    template <typename ToFrame>
    [[nodiscard]] CartesianStateTyped<ToFrame> cast_frame() const;
};

/**
 * @brief Keplerian elements in the units of the orbit databases
 * (AU and degrees), as read from MPC, AstDyS or Horizons.
 */
struct TraditionalElements {
    double a_au;
    double e;
    double i_deg;
    double node_deg;
    double omega_deg;
    double M_deg;
};

/// Epoch, size and shape of a Keplerian orbit.
struct KeplerianShapeAtEpoch {
    time::EpochTDB epoch;
    Distance a;  ///< semi-major axis
    double e;    ///< eccentricity
};

/**
 * @brief Strongly-typed Keplerian Elements
 *
 * An aggregate: build it with positional braces or with from_traditional().
 */
template <typename Frame>
struct KeplerianStateTyped : KeplerianShapeAtEpoch {
    astrometry::Angle i;      // inclination
    astrometry::Angle node;   // longitude of ascending node
    astrometry::Angle omega;  // argument of periapsis
    astrometry::Angle M;      // mean anomaly
    GravitationalParameter gm = GravitationalParameter::sun();

    /**
     * @brief Factory for importing from traditional astronomical databases
     * (MPC, AstDys, etc.)
     *
     * Since databases use raw doubles (usually AU, degrees, MJD), this
     * explicitly forces the caller to acknowledge the units. The Frame is
     * dictated by the template parameter.
     *
     * Example for AstDys (Ecliptic J2000):
     *   auto k = KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
     *       EpochTDB::from_mjd(mjd),
     *       {a_au, e, i_deg, node_deg, omega_deg, M_deg});
     */
    [[nodiscard]] static KeplerianStateTyped from_traditional(
        time::EpochTDB t, const TraditionalElements& elements,
        GravitationalParameter gm_val = GravitationalParameter::sun()) {
        return KeplerianStateTyped{
            t,
            Distance::from_au(elements.a_au),
            elements.e,
            astrometry::Angle::from_deg(elements.i_deg),
            astrometry::Angle::from_deg(elements.node_deg),
            astrometry::Angle::from_deg(elements.omega_deg),
            astrometry::Angle::from_deg(elements.M_deg),
            gm_val};
    }

    [[nodiscard]] double period_days() const {
        double a_au = a.to_au();
        double mu_au = gm.to_au3_d2();
        if (a_au <= 0 || mu_au <= 0) return 0.0;
        return 2.0 * constants::PI * std::sqrt(a_au * a_au * a_au / mu_au);
    }

    [[nodiscard]] double perihelion_au() const { return a.to_au() * (1.0 - e); }
    [[nodiscard]] double aphelion_au() const { return a.to_au() * (1.0 + e); }
};

}  // namespace astdyn::physics

#include "astdyn/coordinates/ReferenceFrame.hpp"

namespace astdyn::physics {

// Template member function definitions (implementation body)
template <typename Frame>
template <typename ToFrame>
CartesianStateTyped<ToFrame> CartesianStateTyped<Frame>::cast_frame() const {
    if constexpr (std::is_same_v<Frame, ToFrame>) {
        return *this;
    } else {
        return CartesianStateTyped<ToFrame>(
            epoch,
            ::astdyn::coordinates::ReferenceFrame::template transform_pos<
                Frame, ToFrame>(position, epoch),
            ::astdyn::coordinates::ReferenceFrame::template transform_vel<
                Frame, ToFrame>(position, velocity, epoch),
            gm);
    }
}

}  // namespace astdyn::physics

#endif  // ASTDYN_CORE_PHYSICS_STATE_HPP

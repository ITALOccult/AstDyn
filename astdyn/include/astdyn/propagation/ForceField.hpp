#ifndef ASTDYN_PROPAGATION_FORCE_FIELD_HPP
#define ASTDYN_PROPAGATION_FORCE_FIELD_HPP

#include "astdyn/core/Constants.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/ephemeris/AsteroidPerturbations.hpp"
#include "astdyn/propagation/PropagatorSettings.hpp"
#include "astdyn/math/Tensor3.hpp"
#include <Eigen/Core>
#include <memory>
#include <stdexcept>
#include <vector>

namespace astdyn::propagation {

namespace force_field {
struct PlanetPosition;
}  // namespace force_field

/**
 * @brief Partial derivatives of the acceleration: the lower half of the
 *        Jacobian of the equations of motion.
 */
struct AccelerationJacobian {
    Eigen::Matrix3d d_position;  ///< dA_i/dr_j [1/day^2]
    Eigen::Matrix3d d_velocity;  ///< dA_i/dv_j [1/day]
};

/// Position and velocity of the integrated body, working frame.
struct PhaseSpacePoint {
    Eigen::Vector3d pos_au;
    Eigen::Vector3d vel_au_d;
};

/**
 * @brief Base interface for force model components (CTFYH Standard)
 */
class ForceModel {
public:
    virtual ~ForceModel() = default;

    /**
     * @brief Compute acceleration [AU/day^2]
     * @param t Time (TDB)
     * @param pos_au Particle position [AU] (Heliocentric or Barycentric
     * depending on field)
     * @param vel_au_d Particle velocity [AU/day]
     * @return Acceleration [AU/day^2]
     */
    virtual Eigen::Vector3d compute_acceleration(
        time::EpochTDB t, const Eigen::Vector3d& pos_au,
        const Eigen::Vector3d& vel_au_d) const = 0;

    /**
     * @brief Gradient of the acceleration wrt position: dA_i/dr_j [1/day^2].
     *
     * This is the Hessian of the potential (with a sign), and it is what the
     * state transition tensor needs to propagate the covariance. It is NOT the
     * same information as the acceleration: an integrator can advance the
     * trajectory with compute_acceleration() alone, but the variational
     * equations of a covariance cannot.
     *
     * Default: throws. A force term supplies this only when its analytic
     * derivative is worth carrying. Terms whose contribution to the tensor is
     * negligible (relativity, Yarkovsky: ~1e-8 of the Keplerian gradient) may
     * legitimately leave it unimplemented and contribute to the acceleration
     * only -- that omission is physics, and belongs in the paper, not a silent
     * shortcut.
     */
    [[nodiscard]] virtual Eigen::Matrix3d acceleration_gradient(
        time::EpochTDB /*t*/, const Eigen::Vector3d& /*pos_au*/,
        const Eigen::Vector3d& /*vel_au_d*/) const {
        throw std::logic_error(
            "acceleration_gradient not implemented for this force term");
    }

    /**
     * @brief Whether acceleration_gradient() is available.
     *
     * Lets the tensor assemble the gradient from only the terms that provide
     * one, and record which terms were skipped, instead of discovering the gap
     * through a thrown exception mid-propagation.
     */
    [[nodiscard]] virtual bool has_acceleration_gradient() const {
        return false;
    }

    /**
     * @brief Second gradient of acceleration: d^2 A_i/dr_j dr_k [1/(AU day^2)].
     *
     * Third spatial derivative of the potential, U_ijk. The state transition
     * tensor needs it for the second-order variational equations (Psi): bias,
     * skewness, and the non-Gaussianity index N. Phi (first-order STM) needs
     * only the Hessian above; Psi cannot be propagated without this.
     *
     * Default: throws, mirroring acceleration_gradient().
     */
    [[nodiscard]] virtual math::Tensor3 acceleration_second_gradient(
        time::EpochTDB /*t*/, const Eigen::Vector3d& /*pos_au*/,
        const Eigen::Vector3d& /*vel_au_d*/) const {
        throw std::logic_error(
            "acceleration_second_gradient not implemented for this force term");
    }

    [[nodiscard]] virtual bool has_acceleration_second_gradient() const {
        return false;
    }

    /**
     * @brief Spectral radius of the acceleration gradient at pos_au [1/day^2].
     *
     * AAS adaptive step control needs max local |2 mu / r^3| (plus J2) across
     * all attractors, not the full Hessian. Kept separate so the step metric
     * does not force a full gradient assembly at every substep.
     */
    [[nodiscard]] virtual double gradient_spectral_radius(
        time::EpochTDB /*t*/, const Eigen::Vector3d& /*pos_au*/) const {
        throw std::logic_error(
            "gradient_spectral_radius not implemented for this force term");
    }
};

/** @brief Settings of the force field and its perturbing bodies. */
class ForceFieldBodies : public ForceModel {
public:
    explicit ForceFieldBodies(
        const PropagatorSettings& settings,
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem = nullptr);

    const PropagatorSettings& settings() const { return settings_; }
    /// The asteroid perturbers in use (nullptr when include_asteroids is off).
    const ephemeris::AsteroidPerturbations* asteroid_perturbations() const {
        return asteroids_.get();
    }
    void update_settings(const PropagatorSettings& s) { settings_ = s; }

protected:
    PropagatorSettings settings_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
    std::shared_ptr<ephemeris::AsteroidPerturbations> asteroids_;

    void load_asteroid_perturbers();
    void select_asteroid_set();
    void report_asteroid_perturbers() const;
};

/** @brief Attraction of the Sun, the planets and the asteroids. */
class GravityTerms : public ForceFieldBodies {
public:
    using ForceFieldBodies::ForceFieldBodies;

protected:
    Eigen::Vector3d central_acceleration(time::EpochTDB t,
                                         const Eigen::Vector3d& pos_au) const;
    Eigen::Vector3d asteroid_acceleration(time::EpochTDB t,
                                          const Eigen::Vector3d& pos_au) const;
    Eigen::Vector3d n_body_perturbation(time::EpochTDB t,
                                        const Eigen::Vector3d& pos_au) const;
    Eigen::Vector3d planet_term(const force_field::PlanetPosition& planet,
                                const Eigen::Vector3d& pos_au,
                                const Eigen::Vector3d& sun_ssb) const;
    Eigen::Vector3d earth_position_au(time::EpochTDB t) const;
};

/** @brief Relativistic and oblateness corrections. */
class SmallGravityTerms : public GravityTerms {
public:
    using GravityTerms::GravityTerms;

protected:
    Eigen::Vector3d relativistic_correction(const Eigen::Vector3d& r,
                                            const Eigen::Vector3d& v) const;
    Eigen::Vector3d j2_correction(time::EpochTDB t,
                                  const Eigen::Vector3d& pos_au) const;
    Eigen::Vector3d sun_j2_acceleration(const Eigen::Vector3d& pos_au) const;
    void add_earth_j2(time::EpochTDB t, const Eigen::Vector3d& pos_au,
                      Eigen::Vector3d& acc_j2) const;
};

/** @brief Yarkovsky effect and radiation pressure. */
class NonGravitationalTerms : public SmallGravityTerms {
public:
    using SmallGravityTerms::SmallGravityTerms;

protected:
    struct HeliocentricState {
        Eigen::Vector3d pos_au;
        Eigen::Vector3d vel_au_d;
    };
    /// Adds Yarkovsky and radiation pressure, when enabled, to acc.
    void add_nongravitational(time::EpochTDB t, const Eigen::Vector3d& pos_au,
                              const Eigen::Vector3d& vel_au_d,
                              Eigen::Vector3d& acc) const;
    HeliocentricState heliocentric_state(time::EpochTDB t,
                                         const Eigen::Vector3d& pos_au,
                                         const Eigen::Vector3d& vel_au_d) const;
    double nongrav_g(double dist_au) const;
    Eigen::Vector3d yarkovsky_acceleration(
        const HeliocentricState& helio) const;
    Eigen::Vector3d radiation_pressure_acceleration(
        const HeliocentricState& helio) const;
};

/** @brief Partial derivatives of the acceleration. */
class ForceFieldJacobian : public NonGravitationalTerms {
public:
    using NonGravitationalTerms::NonGravitationalTerms;

    /**
     * @brief Jacobian of total_acceleration(), term by term with the same
     *        switches, so that a covariance sees exactly the forces of the
     *        trajectory.
     *
     * Unlike acceleration_gradient() (Kepler, solar J2, planets: what the
     * state transition tensor was validated with), this one also carries the
     * asteroid perturbers, relativity (with dA/dv), the Earth's J2 and the
     * non-gravitational terms.
     */
    [[nodiscard]] AccelerationJacobian acceleration_jacobian(
        time::EpochTDB t, const Eigen::Vector3d& pos_au,
        const Eigen::Vector3d& vel_au_d) const;

protected:
    /// Analytic dA/dr of the central body, the planets and the solar J2.
    Eigen::Matrix3d gravity_position_jacobian(
        time::EpochTDB t, const Eigen::Vector3d& pos_au) const;
    /// Analytic dA/dr of the planets, as n_body_perturbation() sums them.
    Eigen::Matrix3d planets_position_jacobian(
        time::EpochTDB t, const Eigen::Vector3d& pos_au) const;
    /// Adds relativity, the Earth's J2 and the non-gravitational terms.
    void add_small_terms_jacobian(time::EpochTDB t,
                                  const PhaseSpacePoint& point,
                                  AccelerationJacobian& jacobian) const;
    /// dA/dr of the Earth's J2, by central differences.
    Eigen::Matrix3d earth_j2_jacobian(time::EpochTDB t,
                                      const Eigen::Vector3d& pos_au) const;
    /// Yarkovsky and radiation pressure, by central differences.
    AccelerationJacobian nongravitational_jacobian(
        time::EpochTDB t, const PhaseSpacePoint& point) const;
};

/**
 * @brief Standard Force Field aggregator
 */
class ForceField : public ForceFieldJacobian {
public:
    using ForceFieldJacobian::ForceFieldJacobian;

    /**
     * @brief Compute total acceleration including all active models
     * Output is in AU/day^2.
     */
    Eigen::Vector3d total_acceleration(time::EpochTDB t,
                                       const Eigen::Vector3d& pos_au,
                                       const Eigen::Vector3d& vel_au_d) const;

    // --- ForceModel interface (implementazioni in ForceField.cpp) ----------
    Eigen::Vector3d compute_acceleration(
        time::EpochTDB t, const Eigen::Vector3d& pos_au,
        const Eigen::Vector3d& vel_au_d) const override {
        return total_acceleration(t, pos_au, vel_au_d);
    }

    [[nodiscard]] Eigen::Matrix3d acceleration_gradient(
        time::EpochTDB t, const Eigen::Vector3d& pos_au,
        const Eigen::Vector3d& vel_au_d) const override;
    [[nodiscard]] bool has_acceleration_gradient() const override {
        return true;
    }

    [[nodiscard]] math::Tensor3 acceleration_second_gradient(
        time::EpochTDB t, const Eigen::Vector3d& pos_au,
        const Eigen::Vector3d& vel_au_d) const override;
    [[nodiscard]] bool has_acceleration_second_gradient() const override {
        return true;
    }

    [[nodiscard]] double gradient_spectral_radius(
        time::EpochTDB t, const Eigen::Vector3d& pos_au) const override;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_FORCE_FIELD_HPP

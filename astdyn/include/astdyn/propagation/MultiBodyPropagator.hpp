#ifndef ASTDYN_PROPAGATION_MULTI_BODY_PROPAGATOR_HPP
#define ASTDYN_PROPAGATION_MULTI_BODY_PROPAGATOR_HPP

#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/math/kahan_sum.hpp"
#include "astdyn/core/physics_state.hpp"
#include "astdyn/propagation/MultiBodyTypes.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include <vector>
#include <string>
#include <memory>

namespace astdyn::propagation {

/**
 * @brief Propagator for systems of mutually interacting bodies
 *
 * Unlike the standard Propagator (which handles a test particle in a
 * fixed planetary background), this class evolves N bodies
 * simultaneously, accounting for their mutual gravitational attractions
 * and the Sun's influence.
 */
class MultiBodyPropagator {
public:
    explicit MultiBodyPropagator(
        std::shared_ptr<Integrator> integrator,
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris = nullptr);

    /**
     * @brief Propagate the system to a target epoch
     *
     * @param initial_states Initial states of all bodies (must be at the same
     * epoch)
     * @param start_time Epoch of initial states
     * @param target_time Target epoch
     * @return Vector of evolved states at the target epoch
     */
    std::vector<MultiBodyState> propagate(
        const std::vector<MultiBodyState>& initial_states,
        time::EpochTDB start_time, time::EpochTDB target_time);

private:
    struct Dynamics {
        double gm_sun;
        std::vector<double> gms;
        size_t n_bodies;
        time::EpochTDB t0_ephemeris;
        std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris;
        bool include_relativity = false;
        bool include_moon = false;

        Eigen::VectorXd operator()(double t_sec,
                                   const Eigen::VectorXd& y) const;

        /// Planets (and Moon) relative to the Sun [AU], empty without an
        /// ephemeris.
        std::vector<Eigen::Vector3d> perturber_positions_au(
            const time::EpochTDB& epoch) const;
        /// Acceleration of body @p i [AU/day^2].
        Eigen::Vector3d acceleration(
            size_t i, const Eigen::VectorXd& y,
            const std::vector<Eigen::Vector3d>& planet_pos) const;
        void add_mutual(size_t i, const Eigen::Vector3d& r1,
                        const Eigen::VectorXd& y,
                        math::CompensatedSum& acc) const;
        void add_planetary(const Eigen::Vector3d& r1,
                           const std::vector<Eigen::Vector3d>& planet_pos,
                           math::CompensatedSum& acc) const;
    };

    std::shared_ptr<Integrator> integrator_;
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris_;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_MULTI_BODY_PROPAGATOR_HPP

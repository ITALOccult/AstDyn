/**
 * @file AASComposition.cpp
 * @brief Drift-kick Yoshida composition of one AAS step.
 */
#include "AASComposition.hpp"

#include "AASField.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/AASCoefficients.hpp"

namespace astdyn::propagation::aas {

namespace {

constexpr int D = SPACE_DIMENSIONS;

/// One composed step. Time advances with the drifts (it is the coordinate
/// conjugate to the energy in the extended phase space): each kick sees the
/// planets at its own epoch. Before 2026-12-05 every kick used the start of
/// the step: on (9091), one year with precision 1e-4, 4.87 km from Horizons.
class Composition {
public:
    Composition(const StepTarget& target, const AASSettings& settings)
        : target_(target),
          gm_primary_(settings.field.gms[0]),
          n_bodies_(settings.field.n_bodies),
          stage_time_(target.walk.t) {}

    /// Yoshida fourth-order drift-kick sequence of length @p h.
    void yoshida4(double h) {
        drift(DRIFT_C1 * h);
        kick(KICK_D1 * h);
        drift(DRIFT_C2 * h);
        kick(KICK_D2 * h);
        drift(DRIFT_C2 * h);
        kick(KICK_D1 * h);
        drift(DRIFT_C1 * h);
    }

private:
    void drift(double h) {
        Walk& walk = target_.walk;
        compensated_add(walk.q, target_.compensation.q, walk.p * h);
        stage_time_ += h;
        if (walk.phi.size() == 0) return;
        const std::size_t n6 = n_bodies_ * STATE_SIZE;
        const std::size_t n3 = n_bodies_ * D;
        walk.phi.block(0, 0, n3, n6) += h * walk.phi.block(n3, 0, n3, n6);
    }

    // The force model has velocity-dependent terms (relativity, Yarkovsky).
    // Evaluated with the velocity at the start of the kick they make the
    // whole scheme first order: (1566) Icarus, one year, AAS - RKF78 was 2.50
    // km at precision 1e-4 and 0.24 km at 1e-5 (0.0004 km without
    // relativity). The kick uses the velocity at its midpoint (one predictor
    // evaluation), second order and symmetric, so the Yoshida composition
    // stays fourth order.
    void kick(double h) {
        Walk& walk = target_.walk;
        const auto n3 = static_cast<Eigen::Index>(n_bodies_ * D);
        const Eigen::VectorXd force_start =
            target_.f(stage_time_, join_state(walk.q, walk.p, n_bodies_))
                .tail(n3);
        const Eigen::VectorXd p_mid = walk.p + KICK_MIDPOINT * h * force_start;
        const Eigen::VectorXd force =
            target_.f(stage_time_, join_state(walk.q, p_mid, n_bodies_))
                .tail(n3);
        target_.stats.num_function_evals++;
        compensated_add(walk.p, target_.compensation.p, force * h);
        if (walk.phi.size() > 0) kick_matrix(h);
        target_.stats.num_function_evals++;
    }

    void kick_matrix(double h) {
        Walk& walk = target_.walk;
        const std::size_t n3 = n_bodies_ * D;
        const std::size_t n6 = n_bodies_ * STATE_SIZE;
        for (std::size_t i = 0; i < n_bodies_; ++i) {
            const Eigen::Matrix3d jf =
                primary_hessian(walk.q.segment<D>(i * D), gm_primary_);
            walk.phi.block(n3 + i * D, 0, D, n6) +=
                h * jf * walk.phi.block(i * D, 0, D, n6);
        }
    }

    const StepTarget& target_;
    double gm_primary_;
    std::size_t n_bodies_;
    double stage_time_;
};

}  // namespace

void symplectic_step(const StepTarget& target, const AASSettings& settings,
                     double ds) {
    Composition composition(target, settings);
    if (settings.order == ORDER_SIX) {
        // Triple jump of the 4th-order scheme (Yoshida 1990): order 6.
        composition.yoshida4(TRIPLE_JUMP_Z1 * ds);
        composition.yoshida4(TRIPLE_JUMP_Z0 * ds);
        composition.yoshida4(TRIPLE_JUMP_Z1 * ds);
    } else {
        composition.yoshida4(ds);
    }
}

}  // namespace astdyn::propagation::aas

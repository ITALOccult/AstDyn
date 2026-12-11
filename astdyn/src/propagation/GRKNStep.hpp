/**
 * @file GRKNStep.hpp
 * @brief One step of the RKN6(4)6FM pair, its error and the step control.
 */
#ifndef ASTDYN_SRC_PROPAGATION_GRKN_STEP_HPP
#define ASTDYN_SRC_PROPAGATION_GRKN_STEP_HPP

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/GRKNIntegrator.hpp"

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <vector>

namespace astdyn::propagation::grkn {

using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;
using Mat66 = Eigen::Matrix<double, STATE_SIZE, STATE_SIZE>;
using Stages = std::array<Vec3, STAGES>;
/// Position or velocity rows of the state transition matrix.
using Variation = Eigen::Matrix<double, SPACE_DIMENSIONS, STATE_SIZE>;
using MatrixStages = std::array<Variation, STAGES>;

/// Position and velocity.
struct Phase {
    Vec3 r;
    Vec3 v;
};

/// Time, phase and (when carried) state transition matrix.
struct Orbit {
    double t;
    Phase phase;
    Mat66 phi;
    bool has_stm;
};

/// A step from @p start of length @p h with stage accelerations @p k.
struct TakenStep {
    const Phase& start;
    double h;
    const Stages& k;
};

/// End of a step with the order 6 (high) and order 4 (low) formulas.
struct StepPair {
    Phase high;
    Phase low;
    Stages k;
    /// Stage accelerations of the matrix rows, filled only by
    /// rkn_step_with_matrix.
    MatrixStages k_phi;
};

/// Where an integration goes and what it records: the state at each
/// checkpoint is appended to @p states; with @p step_times set, also the
/// time and state after every accepted step.
struct Trip {
    double t_end;
    const std::vector<double>& checkpoints;
    std::size_t next_checkpoint;
    double h;
    std::vector<Eigen::VectorXd>& states;
    std::vector<double>* step_times = nullptr;
};

/// Orbit at @p t0 from a 6- or 42-component state.
Orbit orbit_from_state(double t0, const Eigen::VectorXd& y0);

/// 6- or 42-component state of @p orbit.
Eigen::VectorXd state_vector(const Orbit& orbit);

/// Position at stage @p i of @p step (uses the stages before i).
Vec3 stage_position(const TakenStep& step, int i);

/// Computes the step of length @p h from (@p t, @p start).
StepPair rkn_step(const DerivativeFunction& f, double t, const Phase& start,
                  double h);

/// Order 6 and order 4 ends of the step from the stage accelerations.
void combine_stages(StepPair& pair, const Phase& start, double h);

/// RMS of the position difference of the pair, scaled by the tolerance.
double error_norm(const Vec3& r_old, const StepPair& pair, double tolerance);

/// PI controller: the step scaled by the current and previous errors.
double pi_controller(double err, double err_prev, double h);

}  // namespace astdyn::propagation::grkn

#endif  // ASTDYN_SRC_PROPAGATION_GRKN_STEP_HPP

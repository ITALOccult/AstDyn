/**
 * @file GRKNStep.cpp
 * @brief One step of the RKN6(4)6FM pair, its error and the step control.
 */
#include "GRKNStep.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::propagation::grkn {

namespace {
/// The matrix follows the state row by row, as StateTransitionMatrix packs
/// it.
using RowMajor66 =
    Eigen::Matrix<double, STATE_SIZE, STATE_SIZE, Eigen::RowMajor>;
}  // namespace

Orbit orbit_from_state(double t0, const Eigen::VectorXd& y0) {
    Orbit orbit;
    orbit.t = t0;
    orbit.phase.r = y0.head<SPACE_DIMENSIONS>();
    orbit.phase.v = y0.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS);
    orbit.has_stm = (y0.size() == STATE_WITH_STM_SIZE);
    if (orbit.has_stm)
        orbit.phi = Eigen::Map<const RowMajor66>(y0.data() + STATE_SIZE);
    return orbit;
}

Eigen::VectorXd state_vector(const Orbit& orbit) {
    Eigen::VectorXd y(orbit.has_stm ? STATE_WITH_STM_SIZE : STATE_SIZE);
    y.head<SPACE_DIMENSIONS>() = orbit.phase.r;
    y.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS) = orbit.phase.v;
    if (orbit.has_stm)
        Eigen::Map<RowMajor66>(y.data() + STATE_SIZE) = orbit.phi;
    return y;
}

Vec3 stage_position(const TakenStep& step, int i) {
    Vec3 r_i = step.start.r + C[i] * step.h * step.start.v;
    const double h2 = step.h * step.h;
    for (int j = 0; j < i; ++j) r_i += h2 * A[i][j] * step.k[j];
    return r_i;
}

// The RKN pair is built for r'' = f(t, r), but the force model has small
// velocity-dependent terms (relativity, Yarkovsky). They were evaluated with
// v = 0, which on (1566) Icarus gave 108 km after perihelion. The stage
// velocity v + c_i h K_0 is first-order accurate; its error enters only
// through those terms (relative size 1e-8 or less), far below the error of
// the pair.
StepPair rkn_step(const DerivativeFunction& f, double t, const Phase& start,
                  double h) {
    StepPair pair;
    for (int i = 0; i < STAGES; ++i) {
        Eigen::VectorXd stage_state(STATE_SIZE);
        stage_state.head<SPACE_DIMENSIONS>() =
            stage_position({start, h, pair.k}, i);
        stage_state.tail<SPACE_DIMENSIONS>() =
            (i == 0) ? start.v : Vec3(start.v + C[i] * h * pair.k[0]);
        pair.k[i] = f(t + C[i] * h, stage_state).tail<SPACE_DIMENSIONS>();
    }
    combine_stages(pair, start, h);
    return pair;
}

void combine_stages(StepPair& pair, const Phase& start, double h) {
    const double h2 = h * h;
    pair.high = {start.r + h * start.v, start.v};
    pair.low = {start.r + h * start.v, start.v};
    for (int i = 0; i < STAGES; ++i) {
        pair.high.r += h2 * BHAT[i] * pair.k[i];
        pair.high.v += h * BHATD[i] * pair.k[i];
        pair.low.r += h2 * B[i] * pair.k[i];
        pair.low.v += h * BD[i] * pair.k[i];
    }
}

double error_norm(const Vec3& r_old, const StepPair& pair, double tolerance) {
    double sum = 0;
    for (int i = 0; i < SPACE_DIMENSIONS; ++i) {
        const double scale =
            tolerance +
            tolerance * std::max(std::abs(r_old[i]), std::abs(pair.high.r[i]));
        const double e = (pair.high.r[i] - pair.low.r[i]) / scale;
        sum += e * e;
    }
    return std::sqrt(sum / SPACE_DIMENSIONS);
}

double pi_controller(double err, double err_prev, double h) {
    const double factor =
        CONTROLLER_SAFETY *
        std::pow(std::max(err, CONTROLLER_ERROR_FLOOR), -CONTROLLER_ALPHA) *
        std::pow(std::max(err_prev, CONTROLLER_ERROR_FLOOR), CONTROLLER_BETA);
    return h * std::clamp(factor, STEP_FACTOR_MIN, STEP_FACTOR_MAX);
}

}  // namespace astdyn::propagation::grkn

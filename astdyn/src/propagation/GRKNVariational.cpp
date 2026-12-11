/**
 * @file GRKNVariational.cpp
 * @brief State transition matrix of the GRKN integrator.
 */
#include "GRKNVariational.hpp"

namespace astdyn::propagation::grkn {

namespace {

using RowMajor66 =
    Eigen::Matrix<double, STATE_SIZE, STATE_SIZE, Eigen::RowMajor>;

/// Matrix rows at stage @p i: Nystrom positions, first-order velocities,
/// as rkn_step does for the state.
Mat66 stage_matrix(const Mat66& phi, const StepPair& pair, int i, double h) {
    const Variation dr0 = phi.topRows<SPACE_DIMENSIONS>();
    const Variation dv0 = phi.bottomRows<SPACE_DIMENSIONS>();
    Mat66 stage;
    stage.topRows<SPACE_DIMENSIONS>() = dr0 + C[i] * h * dv0;
    for (int j = 0; j < i; ++j)
        stage.topRows<SPACE_DIMENSIONS>() += h * h * A[i][j] * pair.k_phi[j];
    stage.bottomRows<SPACE_DIMENSIONS>() =
        (i == 0) ? dv0 : Variation(dv0 + C[i] * h * pair.k_phi[0]);
    return stage;
}

/// Odd powers of the distance used by the J2 Hessian.
struct RadialPowers {
    double r5;
    double r7;
    double r9;
};

/// Element (i, j) of the J2 Hessian without the factor mu J2 Re^2 / 2.
double j2_element(const Vec3& q, int i, int j, const RadialPowers& p) {
    const double z = q[2];
    const double z2 = z * z;
    const double delta_ij = (i == j) ? 1.0 : 0.0;
    const double delta_iz = (i == 2) ? 1.0 : 0.0;
    const double delta_jz = (j == 2) ? 1.0 : 0.0;
    const double term1 =
        (J2_DIAGONAL_Z2 * z2 / p.r7 - J2_DIAGONAL / p.r5) * delta_ij;
    const double term2 =
        q[i] * (J2_CROSS_Z * z * delta_jz / p.r7 -
                J2_CROSS_Z2 * z2 * q[j] / p.r9 + J2_CROSS * q[j] / p.r7);
    const double term3 = -J2_POLAR * delta_iz *
                         (delta_jz / p.r5 - J2_POLAR_Z * z * q[j] / p.r7);
    return term1 + term2 + term3;
}

Mat3 j2_hessian(const Vec3& q, const GRKNCentralBody& body,
                const RadialPowers& p) {
    const double req2 = body.equatorial_radius_au * body.equatorial_radius_au;
    const double c = J2_HALF * body.gm_au3_day2 * body.j2 * req2;
    Mat3 h_j2;
    for (int i = 0; i < SPACE_DIMENSIONS; ++i)
        for (int j = 0; j < SPACE_DIMENSIONS; ++j)
            h_j2(i, j) = c * j2_element(q, i, j, p);
    return h_j2;
}

}  // namespace

Mat3 potential_hessian(const Vec3& q, const GRKNCentralBody& body) {
    const double r = q.norm();
    const double r2 = r * r;
    const double r3 = r2 * r;
    const double r5 = r3 * r2;
    const double mu = body.gm_au3_day2;
    Mat3 hessian = (-mu / r3) * Mat3::Identity() +
                   (KEPLER_HESSIAN_FACTOR * mu / r5) * (q * q.transpose());
    if (body.j2 != 0.0) {
        const double r7 = r5 * r2;
        hessian += j2_hessian(q, body, {r5, r7, r7 * r2});
    }
    return hessian;
}

void propagate_stm(Mat66& phi, const TakenStep& step,
                   const GRKNCentralBody& body) {
    std::array<Mat3, STAGES> hessians;
    for (int i = 0; i < STAGES; ++i)
        hessians[i] = potential_hessian(stage_position(step, i), body);
    const Variation dr0 = phi.block<SPACE_DIMENSIONS, STATE_SIZE>(0, 0);
    const Variation dv0 =
        phi.block<SPACE_DIMENSIONS, STATE_SIZE>(SPACE_DIMENSIONS, 0);
    const double h = step.h;
    const double h2 = h * h;
    std::array<Variation, STAGES> dr;
    for (int i = 0; i < STAGES; ++i) {
        dr[i] = dr0 + C[i] * h * dv0;
        for (int j = 0; j < i; ++j) dr[i] += h2 * A[i][j] * hessians[j] * dr[j];
    }
    phi.block<SPACE_DIMENSIONS, STATE_SIZE>(0, 0) += h * dv0;
    for (int i = 0; i < STAGES; ++i) {
        phi.block<SPACE_DIMENSIONS, STATE_SIZE>(0, 0) +=
            h2 * BHAT[i] * hessians[i] * dr[i];
        phi.block<SPACE_DIMENSIONS, STATE_SIZE>(SPACE_DIMENSIONS, 0) +=
            h * BHATD[i] * hessians[i] * dr[i];
    }
}

StepPair rkn_step_with_matrix(const DerivativeFunction& f, double t,
                              const Orbit& orbit, double h) {
    StepPair pair;
    const Phase& start = orbit.phase;
    for (int i = 0; i < STAGES; ++i) {
        Eigen::VectorXd stage_state(STATE_WITH_STM_SIZE);
        stage_state.head<SPACE_DIMENSIONS>() =
            stage_position({start, h, pair.k}, i);
        stage_state.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS) =
            (i == 0) ? start.v : Vec3(start.v + C[i] * h * pair.k[0]);
        Eigen::Map<RowMajor66>(stage_state.data() + STATE_SIZE) =
            stage_matrix(orbit.phi, pair, i, h);
        const Eigen::VectorXd d = f(t + C[i] * h, stage_state);
        pair.k[i] = d.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS);
        pair.k_phi[i] = Eigen::Map<const RowMajor66>(d.data() + STATE_SIZE)
                            .bottomRows<SPACE_DIMENSIONS>();
    }
    combine_stages(pair, start, h);
    return pair;
}

void advance_matrix(Mat66& phi, double h, const StepPair& pair) {
    const Variation dv0 = phi.bottomRows<SPACE_DIMENSIONS>();
    phi.topRows<SPACE_DIMENSIONS>() += h * dv0;
    for (int i = 0; i < STAGES; ++i) {
        phi.topRows<SPACE_DIMENSIONS>() += h * h * BHAT[i] * pair.k_phi[i];
        phi.bottomRows<SPACE_DIMENSIONS>() += h * BHATD[i] * pair.k_phi[i];
    }
}

}  // namespace astdyn::propagation::grkn

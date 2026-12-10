#include "astdyn/astrometry/OccultationCovariance.hpp"
#include "astdyn/astrometry/OccultationCovarianceConstants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include <cmath>
#include <stdexcept>

namespace astdyn::astrometry {
namespace {

using namespace occultation_covariance;

/// Unit line of sight and its length.
struct Direction {
    Vector3d rho_hat;
    double rho;
};

Direction line_of_sight(const Vector3d& r, const Vector3d& r_obs) {
    const Vector3d d = r - r_obs;
    const double rho = d.norm();
    if (rho <= 0.0)
        throw std::runtime_error("OccultationCovariance: null line of sight");
    return {d / rho, rho};
}

/// Eq. 7: e_i contracted with d2 u_i / dr_j dr_k, where
/// d2 u_i / dr_j dr_k =
///   (1/rho^2)(3 u_i u_j u_k - delta_ij u_k - delta_ik u_j - delta_jk u_i).
Eigen::Matrix3d contracted_los_hessian(const Vector3d& e,
                                       const Direction& los) {
    const Vector3d& u = los.rho_hat;
    const double eu = e.dot(u);
    Eigen::Matrix3d h;
    for (int j = 0; j < SPACE_DIMENSIONS; ++j)
        for (int k = 0; k < SPACE_DIMENSIONS; ++k)
            h(j, k) = (LOS_HESSIAN_RADIAL * eu * u(j) * u(k) - e(j) * u(k) -
                       e(k) * u(j) - (j == k ? eu : 0.0)) /
                      (los.rho * los.rho);
    return h;
}

/// Eq. 14: bias_a = 1/2 B_ajk C0_jk = 1/2 tr(B_a C0) (both symmetric).
Eigen::Vector2d second_order_bias(const CompositeMap& cm, const Matrix6d& C0) {
    Eigen::Vector2d bias;
    for (int a = 0; a < 2; ++a) bias(a) = (cm.B[a] * C0).trace() / 2.0;
    return bias;
}

/// Eq. 15: A C0 A^T + 1/2 B_ajk B_blm C0_jl C0_km
///       = C_lin + 1/2 tr(B_a C0 B_b C0).
Eigen::Matrix2d second_order_covariance(const CompositeMap& cm,
                                        const Matrix6d& C0,
                                        const Eigen::Matrix2d& C_lin) {
    Eigen::Matrix2d C_xi;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            C_xi(a, b) =
                C_lin(a, b) + (cm.B[a] * C0 * cm.B[b] * C0).trace() / 2.0;
    return C_xi;
}

using Cumulant3 = std::array<std::array<Eigen::Vector2d, 2>, 2>;

/// term_abc = A_aj A_bk B_clm C0_jl C0_km = v_a^T B_c v_b, v_a = C0 A_a^T.
Cumulant3 cumulant_terms(const CompositeMap& cm, const Matrix6d& C0) {
    std::array<Vector6d, 2> v;
    for (int a = 0; a < 2; ++a) v[a] = C0 * cm.A.row(a).transpose();
    Cumulant3 term;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c)
                term[a][b](c) = v[a].transpose() * cm.B[c] * v[b];
    return term;
}

/// Eq. 16: term_abc summed over the three cyclic permutations.
Cumulant3 third_cumulant(const CompositeMap& cm, const Matrix6d& C0) {
    const Cumulant3 term = cumulant_terms(cm, C0);
    Cumulant3 kappa;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c)
                kappa[a][b](c) = term[a][b](c) + term[b][c](a) + term[c][a](b);
    return kappa;
}

}  // namespace

TangentBasis tangent_basis(const Vector3d& s_hat, const Vector3d& pole) {
    const Vector3d s = s_hat.normalized();
    Vector3d e0 = pole.cross(s);
    if (e0.norm() < PARALLEL_POLE_TOLERANCE) {
        throw std::runtime_error(
            "OccultationCovariance: pole is parallel to the line of sight");
    }
    e0.normalize();
    const Vector3d e1 = s.cross(e0);
    return {e0, e1};
}

ProjectionMaps projection_maps(const Vector3d& r, const TangentBasis& basis,
                               const Vector3d& r_obs) {
    const auto los = line_of_sight(r, r_obs);
    ProjectionMaps pm;
    pm.A_h.setZero();
    pm.H_h[0].setZero();
    pm.H_h[1].setZero();
    for (int a = 0; a < 2; ++a) {
        const Vector3d& e = basis[a];
        // Eq. 4: (1/rho)(e - (e.u) u). Reduces to e/rho when e _|_ u, i.e.
        // at the event.
        pm.A_h.block<1, SPACE_DIMENSIONS>(a, 0) =
            ((e - (e.dot(los.rho_hat)) * los.rho_hat) / los.rho).transpose();
        // velocity blocks stay zero
        pm.H_h[a].block<SPACE_DIMENSIONS, SPACE_DIMENSIONS>(0, 0) =
            contracted_los_hessian(e, los);
    }
    return pm;
}

CompositeMap composite_map(const ProjectionMaps& pm, const Matrix6d& Phi,
                           const math::Tensor6& Psi) {
    CompositeMap cm;

    // Eq. 5
    cm.A = pm.A_h * Phi;

    // Eq. 13: B_ajk = A_h[a,p] Psi[p,j,k] + Phi^T H_h[a] Phi
    for (int a = 0; a < 2; ++a) {
        Matrix6d acc = Matrix6d::Zero();
        for (int p = 0; p < STATE_SIZE; ++p) {
            acc += pm.A_h(a, p) * Psi.slice(p);
        }
        acc += Phi.transpose() * pm.H_h[a] * Phi;
        cm.B[a] = acc;
    }
    return cm;
}

Moments moments(const CompositeMap& cm, const Matrix6d& C0) {
    Moments m;
    m.bias = second_order_bias(cm, C0);
    // Eq. 15, linear part: A C0 A^T
    m.C_lin = cm.A * C0 * cm.A.transpose();
    m.C_xi = second_order_covariance(cm, C0, m.C_lin);
    m.kappa = third_cumulant(cm, C0);
    return m;
}

double nonlinearity_index(const CompositeMap& cm, const Matrix6d& C0,
                          const Eigen::Vector2d& n_hat) {
    // Project the maps onto n_hat.
    const Vector6d A_n = (n_hat.transpose() * cm.A).transpose();
    const Matrix6d B_n = n_hat(0) * cm.B[0] + n_hat(1) * cm.B[1];

    // RMS of the second-order term: sqrt(2 B_n:C0:B_n) = sqrt(2 tr(B_n C0 B_n
    // C0))
    const double num = std::sqrt(2.0 * (B_n * C0 * B_n * C0).trace());
    // RMS of the first-order term: sqrt(A_n^T C0 A_n)
    const double den = std::sqrt(A_n.transpose() * C0 * A_n);
    if (den <= 0.0)
        throw std::runtime_error(
            "OccultationCovariance: null first-order term");
    return num / 2.0 / den;
}

}  // namespace astdyn::astrometry

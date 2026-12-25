/**
 * @file AASField.cpp
 * @brief Curvature of the central field and the step sizes of AAS.
 */
#include "AASField.hpp"

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/AASCoefficients.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::propagation::aas {

namespace {

double body_gradient(double r, std::size_t i, const AASCentralField& field) {
    double grad = std::abs(KEPLER_GRADIENT_FACTOR * field.gms[i] / (r * r * r));
    if (i == 0 && field.j2 != 0.0) {
        const double r2 = r * r;
        grad += std::abs(J2_GRADIENT_FACTOR * field.gms[i] * field.j2 *
                         field.r_eq * field.r_eq / (r2 * r2 * r));
    }
    return grad;
}

double smallest_distance_au(const Eigen::VectorXd& q, std::size_t n_bodies) {
    double min_r_au = FAR_DISTANCE_AU;
    for (std::size_t i = 0; i < n_bodies; ++i)
        min_r_au = std::min(
            min_r_au,
            q.segment<SPACE_DIMENSIONS>(i * SPACE_DIMENSIONS).norm());
    return min_r_au;
}

/// Caps of a Sundman step @p g: period fraction, step range, perihelion.
double limited_step(double g, double min_r_au, double gm) {
    const double t_local =
        constants::TWO_PI * std::sqrt(min_r_au * min_r_au * min_r_au / gm);
    g = std::min(g, t_local / PERIOD_FRACTION_LIMIT);
    g = std::clamp(g, MIN_STEP_SIZE_DAYS, MAX_STEP_SIZE_DAYS);
    if (min_r_au < PERIHELION_RADIUS_AU)
        g = std::min(g, PERIHELION_MAX_STEP_DAYS);
    return g;
}

double curvature_step(const Eigen::VectorXd& q, const AASSettings& settings) {
    return settings.precision /
           std::sqrt(std::max(force_gradient(q, settings.field),
                              MIN_GRADIENT_FLOOR));
}

/// Harmonic mean of the metric at @p q and after a step at velocity @p p.
static double averaged_step(const Eigen::VectorXd& q, const Eigen::VectorXd& p,
                            const AASSettings& settings) {
    const double g_n = curvature_step(q, settings);
    const Eigen::VectorXd q_next = q + p * g_n;
    const double g_p = curvature_step(q_next, settings);
    return 2.0 * g_n * g_p / (g_n + g_p);
}

}  // namespace

double force_gradient(const Eigen::VectorXd& q, const AASCentralField& field) {
    double max_grad = 0.0;
    for (std::size_t i = 0; i < field.n_bodies; ++i) {
        const double r =
            q.segment<SPACE_DIMENSIONS>(i * SPACE_DIMENSIONS).norm();
        if (r < MIN_RADIUS_AU) continue;
        max_grad = std::max(max_grad, body_gradient(r, i, field));
    }
    return max_grad;
}

Eigen::Matrix3d primary_hessian(const Eigen::VectorXd& q_body, double gm) {
    const double r = q_body.norm();
    const double r3 = r * r * r;
    const double r5 = r3 * r * r;
    return (-gm / r3) * Eigen::Matrix3d::Identity() +
           (KEPLER_HESSIAN_FACTOR * gm / r5) * (q_body * q_body.transpose());
}

double sundman_step(const Eigen::VectorXd& q, const AASSettings& settings) {
    const double min_r_au = smallest_distance_au(q, settings.field.n_bodies);
    if (!std::isfinite(min_r_au)) return MIN_STEP_SIZE_DAYS;
    return limited_step(curvature_step(q, settings), min_r_au,
                        settings.field.gms[0]);
}

double estimate_step_size(const Eigen::VectorXd& q, const Eigen::VectorXd& p,
                          double target_dt, const AASSettings& settings) {
    if (settings.fixed_step_days > 0.0)
        return std::min(settings.fixed_step_days, target_dt);
    const double min_r_au = smallest_distance_au(q, settings.field.n_bodies);
    if (!std::isfinite(min_r_au)) return MIN_STEP_SIZE_DAYS;
    return std::min(limited_step(averaged_step(q, p, settings), min_r_au,
                                 settings.field.gms[0]),
                    target_dt);
}

}  // namespace astdyn::propagation::aas

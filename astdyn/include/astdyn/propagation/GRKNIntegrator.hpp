/**
 * @file GRKNIntegrator.hpp
 * @brief GRKN: Generalized Runge-Kutta-Nyström integrator, pair 6(4)
 *
 * Implements the RKN6(4)6FM formula of Dormand, El-Mikkawy & Prince (1987),
 * Table 5, IMA J. Numer. Anal. 7, 235–250.
 *
 * Key properties:
 *   - Order 6 for position (y),  order 4 for velocity (y')
 *   - 6 stages, FSAL (First Same As Last): 5 new NFE per accepted step
 *   - Designed for  y'' = f(x, y),  f independent of y'
 *   - Embedded 4th-order pair for adaptive step control
 */

#ifndef ASTDYN_GRKN_INTEGRATOR_HPP
#define ASTDYN_GRKN_INTEGRATOR_HPP

#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/GRKNCoefficients.hpp"
#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "astdyn/core/Dimensions.hpp"
#include <Eigen/Dense>
#include <array>
#include <vector>

namespace astdyn::propagation {

static constexpr int GRKN_S = grkn::STAGES;

class GRKNIntegrator : public Integrator {
public:
    /**
     * @param tolerance    Mixed abs/rel tolerance (default 1e-12)
     * @param initial_step Initial step size [days]
     * @param min_step     Minimum step [days]
     * @param max_step     Maximum step [days]
     * @param mu           GM central body [AU³/day²]  (GMS default)
     * @param j2           J2 coefficient  (0 = off)
     * @param r_eq         Equatorial radius for J2 [AU]
     */
    explicit GRKNIntegrator(double tolerance = GRKN_DEFAULT_TOLERANCE,
                            double initial_step = 1.0,
                            double min_step = DEFAULT_MIN_STEP_DAYS,
                            double max_step = DEFAULT_MAX_STEP_DAYS,
                            double mu = SUN_GM_AU3_DAY2, double j2 = 0.0,
                            double r_eq = SUN_EQUATORIAL_RADIUS_AU);

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         double t0, double tf, std::vector<double>& t_out,
                         std::vector<Eigen::VectorXd>& y_out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

    void set_tolerance(double tol) override { rtol_ = atol_ = tol; }
    void set_min_step(double h) { h_min_ = h; }
    void set_max_step(double h) { h_max_ = h; }
    void set_central_body(double mu, double j2 = 0.0,
                          double r_eq = GRKN_CENTRAL_BODY_RADIUS_AU) {
        mu_ = mu;
        j2_ = j2;
        r_eq_ = r_eq;
    }

private:
    double rtol_, atol_;
    double h_initial_, h_min_, h_max_;
    double mu_, j2_, r_eq_;
    double err_prev_ = 1.0;

    // Butcher-Nystrom tableau RKN6(4)6FM, in GRKNCoefficients.hpp.
    static constexpr std::array<double, GRKN_S> c_ = grkn::C;

    static const double a_[GRKN_S][GRKN_S];

    static constexpr std::array<double, GRKN_S> bhat_ = grkn::BHAT;
    static constexpr std::array<double, GRKN_S> bhatd_ = grkn::BHATD;
    static constexpr std::array<double, GRKN_S> b_ = grkn::B;
    static constexpr std::array<double, GRKN_S> bd_ = grkn::BD;

    using Vec3 = Eigen::Vector3d;
    using Mat3 = Eigen::Matrix3d;
    using Mat66 = Eigen::Matrix<double, STATE_SIZE, STATE_SIZE>;
    using Stages = std::array<Vec3, GRKN_S>;

    void rkn_step(const DerivativeFunction& f, double t, const Vec3& r,
                  const Vec3& v, double h, Vec3& r6, Vec3& v6, Vec3& r4,
                  Vec3& v4, Stages& K) const;

    void propagate_stm(const Vec3& r, const Vec3& v, double h, const Stages& K,
                       Mat66& phi) const;

    Mat3 jacobian(const Vec3& r) const;

    Vec3 stage_pos(const Vec3& r, const Vec3& v, double h, int i,
                   const Stages& K) const;

    double error_norm(const Vec3& r_old, const Vec3& r6, const Vec3& r4) const;

    double pi_controller(double err, double h) const;

    static void split(const Eigen::VectorXd& y, Vec3& r, Vec3& v);
    static Eigen::VectorXd join(const Vec3& r, const Vec3& v,
                                const Mat66* phi = nullptr);

    void adaptive_loop(const DerivativeFunction& f, Vec3& r, Vec3& v,
                       Mat66& phi, bool has_stm, double& t, double t_end,
                       const std::vector<double>& checkpoints,
                       std::vector<double>& t_out,
                       std::vector<Eigen::VectorXd>& y_out);
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_GRKN_INTEGRATOR_HPP

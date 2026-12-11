/**
 * @file Integrator.hpp
 * @brief Numerical integrators for orbital propagation
 *
 * This module provides numerical integration methods for solving
 * ordinary differential equations (ODEs) of the form:
 *   dy/dt = f(t, y)
 *
 * Integrators implemented:
 * - RK4: Classic 4th-order Runge-Kutta (fixed step)
 * - RKF78: Runge-Kutta-Fehlberg 7(8) (adaptive step)
 */

#ifndef ASTDYN_INTEGRATOR_HPP
#define ASTDYN_INTEGRATOR_HPP

#include "astdyn/propagation/IntegratorDefaults.hpp"
#include "astdyn/core/Types.hpp"
#include <Eigen/Dense>
#include <functional>
#include <vector>
#include <atomic>

namespace astdyn::propagation {

namespace explicit_rk {
struct Walk;
struct Start;
struct Segment;
struct EmbeddedStep;
}  // namespace explicit_rk

/**
 * @brief State derivative function signature
 *
 * @param t Current time
 * @param y Current state vector
 * @return dy/dt State derivative
 */
using DerivativeFunction =
    std::function<Eigen::VectorXd(double t, const Eigen::VectorXd& y)>;

/**
 * @brief Integration statistics and diagnostics
 */
struct IntegrationStatistics {
    int num_steps = 0;                      ///< Total steps taken
    int num_function_evals = 0;             ///< Total function evaluations
    int num_rejected_steps = 0;             ///< Steps rejected (adaptive only)
    double min_step_size = 0.0;             ///< Minimum step size used
    double max_step_size = 0.0;             ///< Maximum step size used
    double final_time = 0.0;                ///< Actual final time reached
    double hamiltonian_drift = 0.0;         ///< drift di H reale (oscilla)
    double shadow_hamiltonian_drift = 0.0;  ///< drift di H̃ (quasi-conservato)

    void reset() {
        num_steps = 0;
        num_function_evals = 0;
        num_rejected_steps = 0;
        min_step_size = 0.0;
        max_step_size = 0.0;
        final_time = 0.0;
        hamiltonian_drift = 0.0;
        shadow_hamiltonian_drift = 0.0;
    }

    IntegrationStatistics() = default;
};

/**
 * @brief Base class for numerical integrators
 */
/// Time interval of an integration, from t0 to tf.
struct IntegrationSpan {
    double t0;
    double tf;
};

/// Times and states of the accepted steps of an integration.
struct StepHistory {
    std::vector<double> t;
    std::vector<Eigen::VectorXd> y;
};

class Integrator {
public:
    virtual ~Integrator() = default;

    /**
     * @brief L'integratore ha una tolleranza d'errore regolabile?
     *
     * I metodi a passo fisso (RK4, SABA4) non ne hanno: restituiscono false, e
     * set_tolerance() su di essi non ha effetto. Meglio dichiararlo che
     * accettare in silenzio un valore destinato a essere ignorato.
     */
    virtual bool supports_tolerance() const { return false; }

    /// Tolleranza corrente; 0 se l'integratore non ne ha una.
    virtual double tolerance() const { return 0.0; }

    /// Imposta la tolleranza. Senza effetto se supports_tolerance() e' false.
    virtual void set_tolerance(double) {}

    /**
     * @brief Can it carry the state transition matrix of a fit?
     *
     * True when the whole vector returned by f is integrated, so that the
     * variational equations dPhi/dt = A Phi appended to the state are
     * integrated like the state itself, with the caller's A. AAS and GRKN
     * advance their own Phi with the central-body Hessian alone and SABA4
     * holds six components: false until verified.
     */
    virtual bool integrates_variational_equations() const { return false; }

    /**
     * @brief Asks the integrator to advance the matrix with the variational
     *        equations returned by f, when it has a model of its own.
     *
     * No effect on the integrators that already integrate the whole vector
     * (integrates_variational_equations() is true) or that cannot carry
     * the matrix at all.
     */
    virtual void enable_variational_equations() {}

    /**
     * @brief Integrate from t0 to tf
     *
     * @param f Derivative function dy/dt = f(t, y)
     * @param y0 Initial state at t0
     * @param t0 Initial time
     * @param tf Final time
     * @return Final state at tf
     */
    virtual Eigen::VectorXd integrate(const DerivativeFunction& f,
                                      const Eigen::VectorXd& y0, double t0,
                                      double tf) = 0;

    /**
     * @brief Integrate and store intermediate steps
     *
     * @param f Derivative function
     * @param y0 Initial state
     * @param span Initial and final time
     * @param out Accepted steps: times and states (appended)
     */
    virtual void integrate_steps(const DerivativeFunction& f,
                                 const Eigen::VectorXd& y0,
                                 IntegrationSpan span, StepHistory& out) = 0;

    /**
     * @brief Integrate and return states at specific times
     *
     * @param f Derivative function
     * @param y0 Initial state at t0
     * @param t0 Initial time
     * @param t_targets Sorted list of target times
     * @return States at each target time
     */
    virtual std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) = 0;

    /**
     * @brief Get integration statistics
     */
    const IntegrationStatistics& statistics() const { return stats_; }

    /**
     * @brief Reset statistics
     */
    void reset_statistics() { stats_.reset(); }

protected:
    IntegrationStatistics stats_;
};

/**
 * @brief Classic 4th-order Runge-Kutta integrator (fixed step)
 *
 * RK4 is a robust fixed-step method with O(h^4) local truncation error.
 * Simple and stable for most orbital mechanics problems.
 *
 * The method computes:
 *   k1 = f(t, y)
 *   k2 = f(t + h/2, y + h*k1/2)
 *   k3 = f(t + h/2, y + h*k2/2)
 *   k4 = f(t + h, y + h*k3)
 *   y(t+h) = y(t) + h*(k1 + 2*k2 + 2*k3 + k4)/6
 */
class RK4Integrator : public Integrator {
public:
    /**
     * @brief Construct RK4 integrator
     *
     * @param step_size Fixed integration step size [same units as time]
     */
    explicit RK4Integrator(double step_size);

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

    /**
     * @brief Single RK4 step
     *
     * @param f Derivative function
     * @param t Current time
     * @param y Current state
     * @param h Step size
     * @return New state y(t+h)
     */
    Eigen::VectorXd step(const DerivativeFunction& f, double t,
                         const Eigen::VectorXd& y, double h);

    void set_step_size(double h) { h_ = h; }
    double step_size() const { return h_; }

private:
    /// Fixed steps from walk.t to tf, recorded in history if not null.
    void advance(const DerivativeFunction& f, explicit_rk::Walk& walk,
                 double tf, StepHistory* history);

    double h_;  ///< Fixed step size
};

/**
 * @brief Runge-Kutta-Fehlberg 7(8) adaptive integrator
 *
 * RKF78 uses a pair of 7th and 8th order formulas to estimate
 * local truncation error and adapt step size automatically.
 *
 * This is a high-accuracy method suitable for long-term orbit
 * propagation where efficiency and accuracy are critical.
 *
 * The method uses 13 function evaluations per step but achieves
 * very high accuracy with adaptive step control.
 *
 * Reference: Fehlberg (1968) NASA TR R-287
 */
class RKF78Integrator : public Integrator {
public:
    /**
     * @brief Construct RKF78 integrator
     * @param initial_step Initial step size guess
     * @param tolerance Relative error tolerance (default 1e-12)
     * @param min_step Minimum allowed step size (default 1e-6 days, ~0.1
     * seconds)
     * @param max_step Maximum allowed step size (default 100.0 days)
     */
    explicit RKF78Integrator(double initial_step,
                             double tolerance = RKF78_DEFAULT_TOLERANCE,
                             double min_step = RKF78_DEFAULT_MIN_STEP_DAYS,
                             double max_step = DEFAULT_MAX_STEP_DAYS);

    Eigen::VectorXd integrate(const DerivativeFunction& f,
                              const Eigen::VectorXd& y0, double t0,
                              double tf) override;

    void integrate_steps(const DerivativeFunction& f, const Eigen::VectorXd& y0,
                         IntegrationSpan span, StepHistory& out) override;

    std::vector<Eigen::VectorXd> integrate_at(
        const DerivativeFunction& f, const Eigen::VectorXd& y0, double t0,
        const std::vector<double>& t_targets) override;

    /**
     * @brief Adaptive RKF78 step with error control
     *
     * @param f Derivative function
     * @param t Current time [in/out]
     * @param y Current state [in/out]
     * @param h Current step size [in/out]; on return the next step
     * @return true if step accepted, false if rejected
     *
     * A step at the minimum size is accepted whatever its error.
     */
    bool adaptive_step(const DerivativeFunction& f, double& t,
                       Eigen::VectorXd& y, double& h);

    bool supports_tolerance() const override { return true; }
    void set_tolerance(double tol) override { tolerance_ = tol; }
    double tolerance() const override { return tolerance_; }
    /// Explicit RK on the whole vector: the STM is integrated like the state.
    bool integrates_variational_equations() const override { return true; }

    void set_min_step(double h_min) { h_min_ = h_min; }
    void set_max_step(double h_max) { h_max_ = h_max; }

private:
    std::vector<Eigen::VectorXd> stages(const DerivativeFunction& f,
                                        double t, const Eigen::VectorXd& y,
                                        double h);
    explicit_rk::EmbeddedStep embedded_pair(const DerivativeFunction& f,
                                            double t,
                                            const Eigen::VectorXd& y,
                                            double h);
    double rejected_step(double h, double rel_err);
    double accepted_step(double h, double rel_err);
    void advance(const DerivativeFunction& f, explicit_rk::Walk& walk,
                 double tf, StepHistory* history);
    void collect_segments(const DerivativeFunction& f,
                          const explicit_rk::Start& start, double t_end,
                          std::vector<explicit_rk::Segment>& segments);
    void try_dense_step(const DerivativeFunction& f, explicit_rk::Walk& walk,
                        double h, std::vector<explicit_rk::Segment>& segments);

    double h_initial_;
    double tolerance_;
    double h_min_;
    double h_max_;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_INTEGRATOR_HPP

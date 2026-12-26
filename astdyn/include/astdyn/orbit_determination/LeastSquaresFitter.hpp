/**
 * @file LeastSquaresFitter.hpp
 * @brief Least squares orbit fitter for orbit determination
 * @author AstDyn Team
 * @date 2025-12-09
 *
 * Implements differential correction algorithm:
 * 1. Propagate orbit with STM
 * 2. Compute residuals O-C
 * 3. Build design matrix A = ∂ρ/∂x₀
 * 4. Solve normal equations: (AᵀWA)δx = AᵀWΔρ
 * 5. Update elements: x₀ ← x₀ + δx
 * 6. Iterate until convergence
 */

#ifndef ASTDYN_LEAST_SQUARES_FITTER_HPP
#define ASTDYN_LEAST_SQUARES_FITTER_HPP

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/ODDefaults.hpp"
#include <Eigen/Core>
#include <Eigen/Dense>
#include <optional>
#include <vector>
#include <functional>
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/time/epoch.hpp"
#include "astdyn/core/Switch.hpp"

namespace astdyn::orbit_determination {

/// State, covariance and residuals of a fit.
struct FitStateAndCounts {
    physics::CartesianStateTyped<core::GCRF> state;  ///< Fitted state [r, v]
    astdyn::Matrix6d
        covariance;  ///< Covariance matrix (SI units: m^2, m^2/s, etc.)
    std::vector<ObservationResidual> residuals;

    int num_iterations;
    int num_observations;
    int num_rejected;
};

/**
 * @brief Least squares fit result
 */
struct FitResult : FitStateAndCounts {
    astrometry::Angle rms_ra;
    astrometry::Angle rms_dec;
    astrometry::Angle rms_total;

    double chi_squared;
    bool converged;
};

/**
 * @brief State of a fit iteration: state, its residuals and their RMS.
 */
struct FitIterate {
    physics::CartesianStateTyped<core::GCRF> state;
    std::vector<ObservationResidual> residuals;
    double rms_arcsec = 0.0;
};

/**
 * @brief Accepted line-search step: new iterate and the step scale.
 */
struct LineSearchStep {
    FitIterate iterate;
    double scale = 1.0;
};

/** @brief Tolerance, iterations and rejection of the fit. */
class LeastSquaresOptions {
public:
    /**
     * @brief Set convergence tolerance
     */
    void set_tolerance(double tol) { tolerance_ = tol; }

    /**
     * @brief Set maximum iterations
     */
    void set_max_iterations(int max_iter) { max_iterations_ = max_iter; }

    /**
     * @brief Set outlier rejection threshold (sigma)
     */
    void set_outlier_threshold(double sigma) { outlier_threshold_ = sigma; }

    /**
     * @brief Enable/disable outlier rejection
     */
    void set_outlier_rejection(core::Switch rejection) {
        outlier_rejection_ = core::is_on(rejection);
    }
    /// As above, from a bool.
    [[deprecated(
        "use set_outlier_rejection(core::Switch); will be removed by "
        "2027-03-01")]]
    // uses-cert: ignore[CC-002] deprecated signature, removed by 2027-03-01
    void set_outlier_rejection(bool enable) {
        set_outlier_rejection(core::Switch{enable});
    }

protected:
    double tolerance_ = LSQ_TOLERANCE;
    int max_iterations_ = LSQ_MAX_ITERATIONS;
    double outlier_threshold_ = LSQ_OUTLIER_SIGMA;
    bool outlier_rejection_ = true;
};

/** @brief Linear algebra and rejection of a single iteration. */
class LeastSquaresSteps : public LeastSquaresOptions {
public:
    /**
     * @brief Residual function signature
     */
    using ResidualFunction = std::function<std::vector<ObservationResidual>(
        const physics::CartesianStateTyped<core::GCRF>&, time::EpochTDB)>;

    /**
     * @brief STM function signature
     */
    using STMFunction = std::function<
        std::pair<physics::CartesianStateTyped<core::GCRF>, astdyn::Matrix6d>(
            const physics::CartesianStateTyped<core::GCRF>&, time::EpochTDB,
            time::EpochTDB)>;

protected:
    /**
     * @brief Build design matrix A = ∂ρ/∂x₀
     *
     * For each observation: A_row = (∂ρ/∂x) × Φ(t, t₀), with ∂ρ/∂x the
     * topocentric RA·cos(dec) and Dec partials.
     */
    Eigen::MatrixXd build_design_matrix(
        const std::vector<ObservationResidual>& residuals,
        const physics::CartesianStateTyped<core::GCRF>& state,
        time::EpochTDB epoch, STMFunction stm_func);

    /** @brief Weighted normal equations: correction and covariance. */
    Eigen::Vector<double, STATE_SIZE> solve_normal_equations(
        const Eigen::MatrixXd& A, const Eigen::VectorXd& residuals,
        const Eigen::VectorXd& weights, astdyn::Matrix6d& covariance);

    /** @brief Reject outliers beyond outlier_threshold_ × RMS. */
    int reject_outliers(std::vector<ObservationResidual>& residuals);

    /** @brief RMS, chi² and counts of the final residuals. */
    void compute_statistics(const std::vector<ObservationResidual>& residuals,
                            FitResult& result);

    /** @brief Differential correction of the current iterate [SI]. */
    Eigen::Vector<double, STATE_SIZE> correction(const FitIterate& current,
                                                 time::EpochTDB epoch,
                                                 const STMFunction& stm_func,
                                                 astdyn::Matrix6d& covariance);

    /** @brief Epoch and model functions of one fit. */
    struct FitProblem {
        time::EpochTDB epoch;
        const ResidualFunction& residual_func;
        const STMFunction& stm_func;
    };

    /** @brief Re-apply outlier rejection and refresh the iterate's RMS. */
    void refresh_rejections(FitIterate& current);
};

/**
 * @brief Least squares orbit fitter
 */
class LeastSquaresFitter : public LeastSquaresSteps {
public:
    /**
     * @brief Construct fitter
     */
    LeastSquaresFitter();

    /**
     * @brief Fit orbit to observations
     */
    FitResult fit(const physics::CartesianStateTyped<core::GCRF>& initial_state,
                  time::EpochTDB epoch, ResidualFunction residual_func,
                  STMFunction stm_func);

private:
    /**
     * @brief Halve the correction until the RMS decreases; nullopt when no
     *        step of the line search does.
     */
    std::optional<LineSearchStep> line_search(
        const FitIterate& current, const Eigen::Vector<double, STATE_SIZE>& dx,
        time::EpochTDB epoch, const ResidualFunction& residual_func);

    /**
     * @brief Advance the iterate by one corrected step; true when the fit
     *        stops (converged, or no step lowers the RMS).
     */
    bool should_stop_after_step(FitIterate& current, const FitProblem& problem,
                                FitResult& result);
};

}  // namespace astdyn::orbit_determination

#endif  // ASTDYN_LEAST_SQUARES_FITTER_HPP

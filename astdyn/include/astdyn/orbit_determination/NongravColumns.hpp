/**
 * @file NongravColumns.hpp
 * @brief Non-gravitational A_k fitted with the orbit: their columns of the
 *        design matrix, by central differences of the residuals.
 */
#ifndef ASTDYN_ORBIT_DETERMINATION_NONGRAV_COLUMNS_HPP
#define ASTDYN_ORBIT_DETERMINATION_NONGRAV_COLUMNS_HPP

#include <Eigen/Dense>
#include <stdexcept>
#include <string>
#include <vector>

#include "astdyn/core/Dimensions.hpp"
#include "astdyn/observations/Observation.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorConstants.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorDesign.hpp"
#include "astdyn/orbit_determination/DifferentialCorrectorSettings.hpp"

namespace astdyn::orbit_determination::differential_correction {

using Observations = std::vector<observations::OpticalObservation>;

/**
 * @brief The A_k of diffcorr.nongrav_fit: none, a2, a1a2, a1a2a3.
 * @throws std::invalid_argument for any other name.
 */
inline std::vector<int> nongrav_parameters_named(const std::string& name) {
    if (name == "none") return {};
    if (name == "a2") return {NONGRAV_A2};
    if (name == "a1a2") return {NONGRAV_A1, NONGRAV_A2};
    if (name == "a1a2a3") return {NONGRAV_A1, NONGRAV_A2, NONGRAV_A3};
    throw std::invalid_argument("diffcorr.nongrav_fit: '" + name +
                                "' (none, a2, a1a2, a1a2a3)");
}

/// Number of fitted A_k.
inline int nongrav_count(const DifferentialCorrectorSettings& settings) {
    return static_cast<int>(settings.nongrav_parameters.size());
}

/// The propagation of the fit uses @p a_au_d2 from now on.
inline void use_nongrav(const DifferentialCorrectorSettings& settings,
                        const Eigen::Vector3d& a_au_d2) {
    if (settings.apply_nongrav) settings.apply_nongrav(a_au_d2);
}

/// @p a_au_d2 moved by @p steps (fit units) on the fitted A_k.
inline Eigen::Vector3d nongrav_moved(
    const DifferentialCorrectorSettings& settings,
    const Eigen::Vector3d& a_au_d2, const Eigen::VectorXd& steps) {
    Eigen::Vector3d moved = a_au_d2;
    for (int k = 0; k < nongrav_count(settings); ++k)
        moved(settings.nongrav_parameters[k] - 1) +=
            steps(k) * NONGRAV_FIT_UNIT_AU_D2;
    return moved;
}

/// O-C in RA and Dec of every observation, two rows each [rad].
template <typename Calculator, typename State>
Eigen::VectorXd residual_vector(Calculator& calculator,
                                const Observations& observations,
                                const State& state) {
    const auto residuals = calculator.compute_residuals(observations, state);
    Eigen::VectorXd values(2 * residuals.size());
    for (size_t i = 0; i < residuals.size(); ++i)
        values.segment<2>(2 * i) << residuals[i].residual_ra.to_rad(),
            residuals[i].residual_dec.to_rad();
    return values;
}

/// Inputs of the A_k columns: the model and where it stands.
template <typename Calculator, typename State>
struct NongravPoint {
    Calculator& calculator;
    const Observations& observations;
    const State& state;
    const Eigen::Vector3d& a_au_d2;
};

/// Derivative of the residuals along @p step, by central difference.
template <typename Calculator, typename State>
Eigen::VectorXd nongrav_column(const NongravPoint<Calculator, State>& point,
                               const DifferentialCorrectorSettings& settings,
                               const Eigen::VectorXd& step) {
    use_nongrav(settings, nongrav_moved(settings, point.a_au_d2, step));
    const Eigen::VectorXd above =
        residual_vector(point.calculator, point.observations, point.state);
    use_nongrav(settings, nongrav_moved(settings, point.a_au_d2, -step));
    const Eigen::VectorXd below =
        residual_vector(point.calculator, point.observations, point.state);
    return (below - above) / (2.0 * NONGRAV_STEP_UNITS);
}

/**
 * @brief d(computed RA, Dec)/d(A_k) of every observation, per fit unit:
 *        two rows per observation, one column per fitted A_k.
 *
 * O - C falls when C grows, so the derivative of C is (r(-h) - r(+h)) / 2h.
 * The propagation is left on @c point.a_au_d2.
 */
template <typename Calculator, typename State>
Eigen::MatrixXd nongrav_partials(
    const NongravPoint<Calculator, State>& point,
    const DifferentialCorrectorSettings& settings) {
    const int count = nongrav_count(settings);
    if (count == 0) return {};
    Eigen::MatrixXd partials(2 * point.observations.size(), count);
    for (int k = 0; k < count; ++k) {
        Eigen::VectorXd step = Eigen::VectorXd::Zero(count);
        step(k) = NONGRAV_STEP_UNITS;
        partials.col(k) = nongrav_column(point, settings, step);
    }
    use_nongrav(settings, point.a_au_d2);
    return partials;
}

/// The A_k partials of observation @c index (among all) of the fit.
struct NongravRows {
    const Eigen::MatrixXd& partials;
    size_t index;
    const observations::OpticalObservation& observation;
};

/// The A_k columns of the @p i-th accepted observation, whitened like its
/// rows; they follow every other parameter.
inline void place_nongrav_columns(DesignMatrix& dm, int i,
                                  const NongravRows& rows) {
    const auto& partials = rows.partials;
    if (partials.cols() == 0) return;
    const Eigen::Matrix2d whitening =
        whitening_matrix(rows.observation)
            .value_or(Eigen::Matrix2d::Identity());
    dm.A.block(2 * i, dm.A.cols() - partials.cols(), 2, partials.cols()) =
        whitening * partials.middleRows(2 * rows.index, 2);
}

/**
 * @brief Covariance of the state and of the fitted A_k [au/day^2] from the
 *        inverse of the normal matrix (elements, biases, A_k).
 */
inline Eigen::MatrixXd state_and_nongrav_covariance(
    const Eigen::MatrixXd& inverse, int count) {
    std::vector<int> keep;
    for (int i = 0; i < STATE_SIZE; ++i) keep.push_back(i);
    for (int k = 0; k < count; ++k)
        keep.push_back(static_cast<int>(inverse.rows()) - count + k);
    Eigen::VectorXd unit = Eigen::VectorXd::Ones(STATE_SIZE + count);
    unit.tail(count).setConstant(NONGRAV_FIT_UNIT_AU_D2);
    return unit.asDiagonal() * inverse(keep, keep) * unit.asDiagonal();
}

}  // namespace astdyn::orbit_determination::differential_correction

#endif  // ASTDYN_ORBIT_DETERMINATION_NONGRAV_COLUMNS_HPP

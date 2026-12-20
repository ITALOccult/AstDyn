/**
 * @file OrbitNongrav.cpp
 * @brief Non-gravitational parameters of an orbit.
 */
#include "astdyn/pipeline/OrbitNongrav.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>

#include "OrbitNongravConstants.hpp"
#include "astdyn/core/Dimensions.hpp"

namespace astdyn::pipeline {
namespace {

using namespace orbit_nongrav;

bool is_fitted(const std::vector<int>& fitted, int parameter) {
    return std::find(fitted.begin(), fitted.end(), parameter) != fitted.end();
}

/// Block-diagonal map of the extended .eq1 covariance to ours: the
/// elements through @p jacobian, A2 from 1e-10 au/day^2.
Eigen::MatrixXd extended_jacobian(const astdyn::Matrix6d& jacobian) {
    Eigen::MatrixXd map = Eigen::MatrixXd::Zero(STATE_SIZE + 1,
                                                STATE_SIZE + 1);
    map.topLeftCorner<STATE_SIZE, STATE_SIZE>() = jacobian;
    map(STATE_SIZE, STATE_SIZE) = ORBFIT_A2_UNIT_AU_D2;
    return map;
}

/// Rows and columns of the state and of A2 in our extended covariance.
Eigen::MatrixXd state_and_a2(const NongravParameters& nongrav) {
    const auto a2 = std::find(nongrav.fitted.begin(), nongrav.fitted.end(),
                              A2_PARAMETER);
    const int a2_index =
        STATE_SIZE + static_cast<int>(a2 - nongrav.fitted.begin());
    std::vector<int> keep(STATE_SIZE);
    for (int i = 0; i < STATE_SIZE; ++i) keep[i] = i;
    keep.push_back(a2_index);
    return nongrav.covariance(keep, keep);
}

}  // namespace

std::optional<NongravParameters> nongrav_of(const io::AstDysOrbit& orbit) {
    if (orbit.nongrav_model != ORBFIT_YARKOVSKY_MODEL ||
        orbit.nongrav_values.size() < ORBFIT_VALUE_COUNT)
        return std::nullopt;
    NongravParameters nongrav;
    nongrav.a_au_d2(A2_PARAMETER - 1) =
        orbit.nongrav_values[ORBFIT_A2_VALUE] * ORBFIT_A2_UNIT_AU_D2;
    const bool has_a2_covariance =
        is_fitted(orbit.nongrav_solved, A2_PARAMETER) &&
        orbit.extended_covariance.rows() == STATE_SIZE + 1;
    if (!has_a2_covariance) return nongrav;
    nongrav.fitted = {A2_PARAMETER};
    const Eigen::MatrixXd map =
        extended_jacobian(eq1_cartesian_jacobian(orbit));
    nongrav.covariance = map * orbit.extended_covariance * map.transpose();
    return nongrav;
}

void set_nongrav_records(io::AstDysOrbit& out,
                         const NongravParameters& nongrav) {
    out.nongrav_model = ORBFIT_YARKOVSKY_MODEL;
    out.nongrav_values = {
        0.0, nongrav.a_au_d2(A2_PARAMETER - 1) / ORBFIT_A2_UNIT_AU_D2};
    if (!is_fitted(nongrav.fitted, A2_PARAMETER)) return;
    out.nongrav_solved = {A2_PARAMETER};
    const Eigen::MatrixXd map =
        extended_jacobian(eq1_cartesian_jacobian(out)).inverse();
    out.extended_covariance =
        map * state_and_a2(nongrav) * map.transpose();
    out.covariance = out.extended_covariance.topLeftCorner<STATE_SIZE,
                                                           STATE_SIZE>();
}

std::optional<NongravParameters> nongrav_after_fit(
    const OrbitDeterminationResult& outcome,
    const std::vector<int>& fitted_parameters,
    const std::optional<NongravParameters>& given) {
    if (fitted_parameters.empty() || outcome.nongrav_covariance.size() == 0)
        return given;
    return NongravParameters{outcome.nongrav_au_d2, fitted_parameters,
                             outcome.nongrav_covariance};
}

LoadedOrbit with_fitted_nongrav(LoadedOrbit refined,
                                const OrbitDeterminationResult& outcome,
                                const std::vector<int>& fitted_parameters,
                                const std::string& name) {
    refined.nongrav =
        nongrav_after_fit(outcome, fitted_parameters, refined.nongrav);
    if (!refined.nongrav || refined.nongrav->fitted.empty()) return refined;
    // A_k AstDyS did not fit make the orbit ours.
    refined.source = ITALOCCULT_ORBIT_SOURCE;
    std::cout << "[fit] " << name << ": " << nongrav_summary(*refined.nongrav)
              << "\n";
    return refined;
}

std::string nongrav_summary(const NongravParameters& nongrav) {
    std::string text;
    for (std::size_t k = 0; k < nongrav.fitted.size(); ++k) {
        const int parameter = nongrav.fitted[k];
        const int row = STATE_SIZE + static_cast<int>(k);
        char line[SUMMARY_BUFFER_SIZE];
        std::snprintf(line, sizeof line, "%sA%d = %.4e +/- %.2e au/d^2",
                      text.empty() ? "" : ", ", parameter,
                      nongrav.a_au_d2(parameter - 1),
                      std::sqrt(nongrav.covariance(row, row)));
        text += line;
    }
    return text;
}

AstDynConfig with_nongrav(AstDynConfig config,
                          const std::optional<NongravParameters>& nongrav) {
    if (!nongrav) return config;
    auto& settings = config.propagator_settings;
    settings.include_yarkovsky = true;
    settings.yarkovsky_a1 = nongrav->a_au_d2(0);
    settings.yarkovsky_a2 = nongrav->a_au_d2(1);
    settings.yarkovsky_a3 = nongrav->a_au_d2(2);
    return config;
}

}  // namespace astdyn::pipeline

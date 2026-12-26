/**
 * @file ConfiguratorIntegrator.cpp
 * @brief Configurator: the integrator named in a JSON configuration.
 */
#include "astdyn/core/Configurator.hpp"

#include "astdyn/core/ConfiguratorDefaults.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"
#include "astdyn/propagation/GaussIntegrator.hpp"
#include "astdyn/propagation/Integrator.hpp"
#include "astdyn/propagation/OrbFitIntegrator.hpp"
#include "astdyn/propagation/RadauIntegrator.hpp"
#include "astdyn/propagation/saba4_integrator.hpp"

#include <string>
#include <utility>

namespace astdyn::core {

using json = nlohmann::json;

namespace {

namespace defaults = configurator_defaults;
using IntegratorPtr = std::shared_ptr<propagation::Integrator>;

/// The "integrator" object, with the step and tolerance common to all.
struct IntegratorRequest {
    const json& cfg;
    double initial_step;
    double tolerance;
};

IntegratorPtr make_orbfit_dp(const IntegratorRequest& r) {
    const double min_step = r.cfg.value("min_step", defaults::MIN_STEP_DAYS);
    const double max_step =
        r.cfg.value("max_step", defaults::ORBFIT_DP_MAX_STEP_DAYS);
    return std::make_shared<propagation::OrbFitDPIntegrator>(
        r.initial_step, r.tolerance, min_step, max_step);
}

IntegratorPtr make_rk4(const IntegratorRequest& r) {
    return std::make_shared<propagation::RK4Integrator>(r.initial_step);
}

IntegratorPtr make_orbfit_rk4(const IntegratorRequest& r) {
    return std::make_shared<propagation::OrbFitRK4Integrator>(r.initial_step);
}

IntegratorPtr make_aas(const IntegratorRequest& r) {
    const double precision = r.cfg.value("precision", defaults::AAS_PRECISION);
    return std::make_shared<propagation::AASIntegrator>(precision);
}

IntegratorPtr make_radau(const IntegratorRequest& r) {
    const double min_step =
        r.cfg.value("min_step", defaults::RADAU_MIN_STEP_DAYS);
    const double max_step = r.cfg.value("max_step", defaults::MAX_STEP_DAYS);
    const int max_newton_iter =
        r.cfg.value("max_newton_iter", defaults::RADAU_NEWTON_ITERATIONS);
    return std::make_shared<propagation::RadauIntegrator>(
        propagation::RadauSettings{r.initial_step, r.tolerance, min_step,
                                   max_step, max_newton_iter});
}

IntegratorPtr make_saba4(const IntegratorRequest& r) {
    const double min_step = r.cfg.value("min_step", defaults::MIN_STEP_DAYS);
    const double max_step = r.cfg.value("max_step", defaults::MAX_STEP_DAYS);
    return std::make_shared<propagation::SABA4Integrator>(
        r.initial_step, r.tolerance, min_step, max_step);
}

IntegratorPtr make_gauss(const IntegratorRequest& r) {
    const double req_accuracy =
        r.cfg.value("req_accuracy", defaults::GAUSS_ACCURACY);
    return std::make_shared<propagation::GaussIntegrator>(
        propagation::GaussSettings{r.initial_step, req_accuracy});
}

IntegratorPtr make_rkf78(const IntegratorRequest& r) {
    const double min_step = r.cfg.value("min_step", defaults::MIN_STEP_DAYS);
    const double max_step = r.cfg.value("max_step", defaults::MAX_STEP_DAYS);
    return std::make_shared<propagation::RKF78Integrator>(
        r.initial_step, r.tolerance, min_step, max_step);
}

using IntegratorFactory = IntegratorPtr (*)(const IntegratorRequest&);

/// Integrator types by name; any other name gives RKF78.
const std::pair<const char*, IntegratorFactory> FACTORIES[] = {
    {"OrbFitDP", make_orbfit_dp}, {"RK4", make_rk4},
    {"OrbFitRK4", make_orbfit_rk4}, {"AAS", make_aas},
    {"Radau", make_radau},        {"Radau15", make_radau},
    {"SABA4", make_saba4},        {"Gauss", make_gauss}};

}  // namespace

std::shared_ptr<propagation::Integrator> DynamicsConfigurator::createIntegrator(
    const json& j) {
    if (!j.contains("integrator"))
        return std::make_shared<propagation::RKF78Integrator>(
            defaults::INITIAL_STEP_DAYS, defaults::TOLERANCE);
    const json& cfg = j["integrator"];
    const std::string type = cfg.value("type", "RKF78");
    const IntegratorRequest request{
        cfg, cfg.value("initial_step", defaults::INITIAL_STEP_DAYS),
        cfg.value("tolerance", defaults::TOLERANCE)};
    for (const auto& [name, factory] : FACTORIES) {
        if (type == name) return factory(request);
    }
    return make_rkf78(request);
}

}  // namespace astdyn::core

// Integrators built from the JSON configuration.
#include <gtest/gtest.h>

#include "astdyn/core/Configurator.hpp"

#include <nlohmann/json.hpp>

using astdyn::core::Configurator;

// "req_accuracy" is the tolerance of the Gauss integrator and "initial_step"
// its first step: the two were swapped, so the integrator started with a
// 1e-12 day step and a tolerance equal to the step.
TEST(ConfiguratorIntegrator, GaussTakesStepAndAccuracyInOrder) {
    const auto config = nlohmann::json::parse(
        R"({"integrator": {"type": "Gauss", "initial_step": 0.5,
                           "req_accuracy": 1e-11}})");
    const auto integrator = Configurator::createIntegrator(config);
    ASSERT_TRUE(integrator);
    EXPECT_DOUBLE_EQ(integrator->tolerance(), 1e-11);
}

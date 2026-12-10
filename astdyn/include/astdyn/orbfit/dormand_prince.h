#pragma once
// Dormand-Prince 5(4) tableau and step-size control shared by
// orbfit::propagate and astdyn::propagation::OrbFitDPIntegrator.
// Coefficients only, no functions.

namespace orbfit {

// Nodes c_i
constexpr double DP_C2 = 0.2, DP_C3 = 0.3, DP_C4 = 0.8;

// Stage coefficients a_ij
constexpr double DP_A21 = 1.0 / 5, DP_A31 = 3.0 / 40, DP_A32 = 9.0 / 40,
                 DP_A41 = 44.0 / 45, DP_A42 = -56.0 / 15, DP_A43 = 32.0 / 9,
                 DP_A51 = 19372.0 / 6561, DP_A52 = -25360.0 / 2187,
                 DP_A53 = 64448.0 / 6561, DP_A54 = -212.0 / 729,
                 DP_A61 = 9017.0 / 3168, DP_A62 = -355.0 / 33,
                 DP_A63 = 46732.0 / 5247, DP_A64 = 49.0 / 176,
                 DP_A65 = -5103.0 / 18656;

// Fifth-order weights b_i
constexpr double DP_B1 = 35.0 / 384, DP_B3 = 500.0 / 1113,
                 DP_B4 = 125.0 / 192, DP_B5 = -2187.0 / 6784,
                 DP_B6 = 11.0 / 84;

// Error weights e_i (fifth minus fourth order)
constexpr double DP_E1 = 71.0 / 57600, DP_E3 = -71.0 / 16695,
                 DP_E4 = 71.0 / 1920, DP_E5 = -17253.0 / 339200,
                 DP_E6 = 22.0 / 525, DP_E7 = -1.0 / 40;

// Function evaluations per attempted step (FSAL not used)
constexpr int DP_EVALUATIONS_PER_STEP = 7;

// Step-size controller: factor = SAFETY * (1 / (err + FLOOR))^EXPONENT,
// limited to [MIN_FACTOR, MAX_FACTOR]
constexpr double DP_SAFETY = 0.9;
constexpr double DP_ERROR_FLOOR = 1e-10;
constexpr double DP_EXPONENT = 0.2;
constexpr double DP_MIN_FACTOR = 0.2;
constexpr double DP_MAX_FACTOR = 10.0;

// Attempted steps before giving up
constexpr int DP_MAX_STEPS = 1000000;

}  // namespace orbfit

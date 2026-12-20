#pragma once
/// OrbFit's model 1 of the NGR record, and the A_k of PropagatorSettings.

#include <cstddef>

namespace astdyn::pipeline::orbit_nongrav {

inline constexpr int ORBFIT_YARKOVSKY_MODEL = 1;
/// NGR of model 1: area to mass ratio, then A2.
inline constexpr std::size_t ORBFIT_VALUE_COUNT = 2;
inline constexpr std::size_t ORBFIT_A2_VALUE = 1;
/// 1-based number of A2 in the NGR record and in our A1, A2, A3.
inline constexpr int A2_PARAMETER = 2;
/// Room for the summary of one A_k.
inline constexpr int SUMMARY_BUFFER_SIZE = 64;
/// OrbFit writes A2 in units of 1e-10 au/day^2.
inline constexpr double ORBFIT_A2_UNIT_AU_D2 = 1.0e-10;

}  // namespace astdyn::pipeline::orbit_nongrav

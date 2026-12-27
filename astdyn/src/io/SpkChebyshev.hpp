#pragma once
/// States from the Chebyshev records of SPK type 2 segments.

#include <span>

#include "SpkConstants.hpp"

namespace astdyn::io::spk {

/// State of a type 2 record: MID, RADIUS, coefficients of the three axes.
StateVector type2_state(std::span<const double> record, double et);

}  // namespace astdyn::io::spk

#pragma once
/// States from the Chebyshev records of SPK type 2 segments.

#include <vector>

#include "SpkConstants.hpp"

namespace astdyn::io::spk {

/// State of a type 2 record (MID, RADIUS, coefficients) of size @p rsize.
StateVector type2_state(const std::vector<double>& record, int rsize,
                        double et);

}  // namespace astdyn::io::spk

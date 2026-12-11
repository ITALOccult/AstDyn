#pragma once
/// Right ascension samples without the 360 -> 0 jump.

#include <vector>

namespace astdyn::catalog::integration {

/// Each sample shifted by whole turns to stay within half a turn of the
/// previous one, so a Chebyshev fit sees a smooth series across 0h. The
/// result may leave [0, 360); consumers use RA through sin and cos.
void make_ra_continuous(std::vector<double>& ra_deg);

}  // namespace astdyn::catalog::integration

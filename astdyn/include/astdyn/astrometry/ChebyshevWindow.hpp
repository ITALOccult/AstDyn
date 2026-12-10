/**
 * @file ChebyshevWindow.hpp
 * @brief Time interval and polynomial degree of a Chebyshev ephemeris.
 */
#ifndef ASTDYN_ASTROMETRY_CHEBYSHEV_WINDOW_HPP
#define ASTDYN_ASTROMETRY_CHEBYSHEV_WINDOW_HPP

#include "astdyn/astrometry/ChebyshevDefaults.hpp"
#include "astdyn/time/epoch.hpp"

namespace astdyn::astrometry {

/// Interval covered by daily Chebyshev segments, and their degree.
struct ChebyshevWindow {
    time::EpochTDB start;                   ///< first epoch (TDB)
    time::EpochTDB end;                     ///< last epoch (TDB)
    int degree = DEFAULT_CHEBYSHEV_DEGREE;  ///< polynomial degree
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_CHEBYSHEV_WINDOW_HPP

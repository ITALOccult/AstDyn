/**
 * @file HealpixConstants.hpp
 * @brief Constants of the HEALPix RING tessellation (Gorski et al. 2005).
 */
#ifndef ASTDYN_OBSERVATIONS_HEALPIX_CONSTANTS_HPP
#define ASTDYN_OBSERVATIONS_HEALPIX_CONSTANTS_HPP

namespace astdyn::observations::healpix {

/// |cos(colatitude)| beyond which a pixel belongs to a polar cap.
inline constexpr double POLAR_CAP_Z = 2.0 / 3.0;
/// Base pixels around the equator, and the factor of the pixel count.
inline constexpr int BASE_PIXELS_PER_RING = 4;
inline constexpr int BASE_PIXELS = 12;
inline constexpr double EQUATORIAL_SLOPE = 0.75;
inline constexpr double CAP_AREA_FACTOR = 3.0;
/// Pixel centres sit half a pixel from the ring origin.
inline constexpr double HALF_PIXEL = 0.5;

}  // namespace astdyn::observations::healpix

#endif  // ASTDYN_OBSERVATIONS_HEALPIX_CONSTANTS_HPP

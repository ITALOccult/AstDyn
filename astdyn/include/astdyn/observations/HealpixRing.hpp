/**
 * @file HealpixRing.hpp
 * @brief Pixel of a direction in the HEALPix RING ordering (Gorski et al.
 *        2005), the tessellation of the JPL catalogue debiasing maps.
 */
#ifndef ASTDYN_OBSERVATIONS_HEALPIX_RING_HPP
#define ASTDYN_OBSERVATIONS_HEALPIX_RING_HPP

#include <cmath>

#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/HealpixConstants.hpp"

namespace astdyn::observations::healpix {

/// Pixels of the tessellation with @p nside.
inline int pixel_count(int nside) { return BASE_PIXELS * nside * nside; }

/// Longitude in units of a quarter turn, in [0, 4).
inline double quarter_turns(double phi_rad) {
    const double wrapped = std::fmod(phi_rad, constants::TWO_PI);
    return (wrapped < 0.0 ? wrapped + constants::TWO_PI : wrapped) /
           constants::HALF_PI;
}

/// Pixel of the equatorial belt.
inline int equatorial_pixel(int nside, double z, double turns) {
    const double base = nside * (HALF_PIXEL + turns);
    const double slope = nside * z * EQUATORIAL_SLOPE;
    const int up = static_cast<int>(base - slope);
    const int down = static_cast<int>(base + slope);
    const int ring = nside + 1 + up - down;
    const int shift = 1 - (ring & 1);
    const int ring_length = BASE_PIXELS_PER_RING * nside;
    const int in_ring = ((up + down - nside + shift + 1) / 2) % ring_length;
    const int cap_pixels = 2 * nside * (nside - 1);
    return cap_pixels + (ring - 1) * ring_length + in_ring;
}

/// Pixel of a polar cap.
inline int polar_pixel(int nside, double z, double turns) {
    const double fraction = turns - static_cast<int>(turns);
    const double extent =
        nside * std::sqrt(CAP_AREA_FACTOR * (1.0 - std::abs(z)));
    const int up = static_cast<int>(fraction * extent);
    const int down = static_cast<int>((1.0 - fraction) * extent);
    const int ring = up + down + 1;
    const int in_ring =
        static_cast<int>(turns * ring) % (BASE_PIXELS_PER_RING * ring);
    if (z > 0.0) return 2 * ring * (ring - 1) + in_ring;
    return pixel_count(nside) - 2 * ring * (ring + 1) + in_ring;
}

/// Pixel (RING ordering) of right ascension @p ra_rad, declination
/// @p dec_rad.
inline int ring_pixel(int nside, double ra_rad, double dec_rad) {
    const double z = std::sin(dec_rad);
    const double turns = quarter_turns(ra_rad);
    if (std::abs(z) <= POLAR_CAP_Z) return equatorial_pixel(nside, z, turns);
    return polar_pixel(nside, z, turns);
}

}  // namespace astdyn::observations::healpix

#endif  // ASTDYN_OBSERVATIONS_HEALPIX_RING_HPP

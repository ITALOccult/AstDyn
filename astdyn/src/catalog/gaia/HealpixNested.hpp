#pragma once
/// HEALPix NESTED pixel numbering for a power-of-two NSIDE.

#include <cstdint>

namespace ioc::gaia::healpix {

/// Colatitude and longitude, radians.
struct SphericalAngles {
    double theta;
    double phi;
};

/// Pixel containing the direction (theta, phi).
uint32_t ang2pix_nest(uint32_t nside, const SphericalAngles& angles);

/// Centre of a pixel.
SphericalAngles pix2ang_nest(uint32_t nside, uint32_t pixel);

}  // namespace ioc::gaia::healpix

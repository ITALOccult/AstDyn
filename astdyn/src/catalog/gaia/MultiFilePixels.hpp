#pragma once
/// Pixels of the multi-file V2 index: the numbering of the external
/// rebuild_healpix_index.cpp, which is NOT the standard HEALPix NESTED one.

#include <cstdint>
#include <vector>

namespace ioc::gaia::multifile {

/// Great-circle distance, degrees (haversine).
double angular_distance_deg(double ra1, double dec1, double ra2,
                            double dec2);

/// Pixel number of (ra, dec), degrees.
uint32_t pixel_of(uint32_t nside, double ra, double dec);

/// A cone on the sky, degrees.
struct Cone {
    double ra;
    double dec;
    double radius;
};

/// Pixels met by a grid of points sampling the cone plus one pixel,
/// sorted and unique.
std::vector<uint32_t> pixels_in_cone(uint32_t nside, const Cone& cone);

}  // namespace ioc::gaia::multifile

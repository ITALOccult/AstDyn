#include <astdyn/catalog/gaia/gaia_mag18_catalog_v2.h>

#include "HealpixNested.hpp"
#include "Mag18V2Constants.hpp"

#include <algorithm>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace ioc::gaia {

namespace {

using namespace mag18_v2;

// Without OpenMP (ASTDYN_USE_OPENMP=OFF) the library must still link.
size_t default_threads() {
#ifdef _OPENMP
    const auto threads = static_cast<size_t>(omp_get_max_threads());
#else
    const size_t threads = 1;
#endif
    return threads == 0 ? FALLBACK_THREADS : threads;
}

/// Angle between the cone centre and a pixel centre, radians.
double centre_distance_rad(const healpix::SphericalAngles& centre,
                           const healpix::SphericalAngles& pixel) {
    const double cos_dist =
        sin(centre.theta) * sin(pixel.theta) * cos(centre.phi - pixel.phi) +
        cos(centre.theta) * cos(pixel.theta);
    return acos(std::max(-1.0, std::min(1.0, cos_dist)));
}

/// Pixels whose centre is within @p radius_rad of @p centre, plus the size
/// of a pixel.
static std::vector<uint32_t> pixels_around(
    uint32_t nside, const healpix::SphericalAngles& centre, double radius_rad) {
    const uint32_t npix = BASE_PIXELS * nside * nside;
    const double pixel_size =
        sqrt(FULL_SPHERE_FACTOR * PI / npix) * PIXEL_SIZE_MARGIN;
    std::vector<uint32_t> pixels;
    for (uint32_t pix = 0; pix < npix; ++pix)
        if (centre_distance_rad(centre, healpix::pix2ang_nest(nside, pix)) <=
            radius_rad + pixel_size)
            pixels.push_back(pix);
    return pixels;
}

}  // namespace

Mag18V2Parallelism::Mag18V2Parallelism()
    : enabled_(true), num_threads_(default_threads()) {}

void Mag18V2Parallelism::enableParallelProcessing(size_t num_threads) {
    enabled_.store(true);
    if (num_threads == 0) {
        num_threads_ = default_threads();
        return;
    }
    num_threads_ = num_threads;
#ifdef _OPENMP
    omp_set_num_threads(static_cast<int>(num_threads));
#endif
}

void Mag18V2Parallelism::disableParallelProcessing() {
    enabled_.store(false);
    num_threads_ = default_threads();
}

uint32_t Mag18V2Layout::getHEALPixPixel(double ra, double dec) const {
    return healpix::ang2pix_nest(
        header_.healpix_nside,
        {(RIGHT_ANGLE_DEG - dec) * DEG2RAD, ra * DEG2RAD});
}

std::vector<uint32_t> Mag18V2Layout::getPixelsInCone(double ra, double dec,
                                                     double radius) const {
    return pixels_around(header_.healpix_nside,
                         {(RIGHT_ANGLE_DEG - dec) * DEG2RAD, ra * DEG2RAD},
                         radius * DEG2RAD);
}

}  // namespace ioc::gaia

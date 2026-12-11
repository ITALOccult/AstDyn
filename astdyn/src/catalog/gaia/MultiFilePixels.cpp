#include "MultiFilePixels.hpp"

#include "MultiFileConstants.hpp"

#include <algorithm>
#include <cmath>

namespace ioc::gaia::multifile {

namespace {

// The unsigned NSIDE in mixed arithmetic is kept on purpose: the numbers
// must be those of the index builder.
uint32_t equatorial_pixel(uint32_t nside, double z, double phi) {
    const double TWOPI = 2.0 * M_PI;
    const double temp1 = nside * (HALF + phi / TWOPI);
    const double temp2 = nside * z * EQUATORIAL_Z_SCALE;
    const auto jp = static_cast<int32_t>(temp1 - temp2);
    const auto jm = static_cast<int32_t>(temp1 + temp2);
    const int32_t ir = nside + 1 + jp - jm;
    const int32_t kshift = 1 - (ir & 1);
    const int32_t ip = (jp + jm - nside + kshift + 1) / 2;
    const int32_t iphi = ip % (RING_PIXELS_FACTOR * nside);
    return (ir - 1) * RING_PIXELS_FACTOR * nside + iphi;
}

uint32_t polar_pixel(uint32_t nside, double z, double phi) {
    const double HALFPI = M_PI / 2.0;
    const double tp = phi / HALFPI;
    const double tmp = nside * sqrt(CAP_AREA_FACTOR * (1.0 - fabs(z)));
    const auto last = static_cast<int32_t>(nside - 1);
    const int32_t jp = std::min(static_cast<int32_t>(tp * tmp), last);
    const int32_t jm = std::min(static_cast<int32_t>((1.0 - tp) * tmp), last);
    int32_t face = static_cast<int32_t>(phi * 2.0 / M_PI);
    if (!(z > 0)) face += SOUTH_FACE_OFFSET;
    return face * nside * nside + jp * nside + jm;
}

/// Pixel of the colatitude theta and longitude phi, radians.
uint32_t ang2pix(uint32_t nside, double theta, double phi) {
    const double z = cos(theta);
    if (fabs(z) <= POLAR_CAP_Z) return equatorial_pixel(nside, z, phi);
    return polar_pixel(nside, z, phi);
}

double normalized_ra(double ra) {
    while (ra < 0) ra += FULL_CIRCLE_DEG;
    while (ra >= FULL_CIRCLE_DEG) ra -= FULL_CIRCLE_DEG;
    return ra;
}

/// Sampling grid of a cone: declination band, RA half width and step.
struct SampleGrid {
    double dec_min;
    double dec_max;
    double ra_width;
    double step;
    double reach;
    uint32_t nside;
};

SampleGrid grid_of(uint32_t nside, const Cone& cone) {
    const double pixel_size =
        HALF_CIRCLE_DEG / (PIXEL_SPAN_DIVISOR * nside);
    const double cos_dec = std::cos(cone.dec * M_PI / HALF_CIRCLE_DEG);
    return {std::max(-POLE_DEC_DEG, cone.dec - cone.radius - pixel_size),
            std::min(POLE_DEC_DEG, cone.dec + cone.radius + pixel_size),
            (cos_dec > MIN_COS_DEC) ? (cone.radius + pixel_size) / cos_dec
                                    : HALF_CIRCLE_DEG,
            std::min(pixel_size / 2.0, cone.radius / RADIUS_SAMPLES),
            cone.radius + pixel_size, nside};
}

void add_ring_samples(std::vector<uint32_t>& pixels, const Cone& cone,
                      const SampleGrid& grid, double test_dec) {
    for (double test_ra = cone.ra - grid.ra_width;
         test_ra <= cone.ra + grid.ra_width; test_ra += grid.step) {
        const double ra = normalized_ra(test_ra);
        if (angular_distance_deg(cone.ra, cone.dec, ra, test_dec) <=
            grid.reach)
            pixels.push_back(pixel_of(grid.nside, ra, test_dec));
    }
}

}  // namespace

double angular_distance_deg(double ra1, double dec1, double ra2,
                            double dec2) {
    const double deg2rad = M_PI / HALF_CIRCLE_DEG;
    const double dra = (ra2 - ra1) * deg2rad;
    const double ddec = (dec2 - dec1) * deg2rad;
    const double a = std::sin(ddec / 2) * std::sin(ddec / 2) +
                     std::cos(dec1 * deg2rad) * std::cos(dec2 * deg2rad) *
                         std::sin(dra / 2) * std::sin(dra / 2);
    return 2.0 * std::atan2(std::sqrt(a), std::sqrt(1 - a)) / deg2rad;
}

uint32_t pixel_of(uint32_t nside, double ra, double dec) {
    const double theta = (POLE_DEC_DEG - dec) * M_PI / HALF_CIRCLE_DEG;
    double phi = ra * M_PI / HALF_CIRCLE_DEG;
    if (phi < 0) phi += 2 * M_PI;
    if (phi >= 2 * M_PI) phi -= 2 * M_PI;
    return ang2pix(nside, theta, phi);
}

std::vector<uint32_t> pixels_in_cone(uint32_t nside, const Cone& cone) {
    std::vector<uint32_t> pixels{pixel_of(nside, cone.ra, cone.dec)};
    const SampleGrid grid = grid_of(nside, cone);
    // A zero (or negative) radius gives no sampling step: the centre
    // pixel is all the cone can touch.
    if (!(grid.step > 0.0)) return pixels;
    for (double test_dec = grid.dec_min; test_dec <= grid.dec_max;
         test_dec += grid.step)
        add_ring_samples(pixels, cone, grid, test_dec);
    std::sort(pixels.begin(), pixels.end());
    pixels.erase(std::unique(pixels.begin(), pixels.end()), pixels.end());
    return pixels;
}

}  // namespace ioc::gaia::multifile

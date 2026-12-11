#include "HealpixNested.hpp"

#include "HealpixNestedConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace ioc::gaia::healpix {

namespace {

/// Face and position inside it.
struct FacePixel {
    uint32_t face;
    uint32_t ix;
    uint32_t iy;
};

uint32_t spread_bits(uint32_t value) {
    uint32_t spread = 0;
    for (int bit = 0; bit < INDEX_BITS; ++bit)
        spread |= ((value >> bit) & 1U) << (2 * bit);
    return spread;
}

uint32_t compress_bits(uint32_t value) {
    uint32_t packed = 0;
    for (int bit = 0; bit < INDEX_BITS; ++bit)
        packed |= ((value >> (2 * bit)) & 1U) << bit;
    return packed;
}

uint32_t nest_of(uint32_t nside, const FacePixel& f) {
    return f.face * nside * nside + spread_bits(f.ix) +
           (spread_bits(f.iy) << 1);
}

FacePixel equatorial_face(uint32_t nside, double z, double tt) {
    const double temp1 = nside * (HALF + tt);
    const double temp2 = nside * z * EQUATORIAL_Z_SCALE;
    const auto jp = static_cast<uint32_t>(temp1 - temp2);
    const auto jm = static_cast<uint32_t>(temp1 + temp2);
    const uint32_t ifp = jp / nside;
    const uint32_t ifm = jm / nside;
    const uint32_t face = ifp == ifm  ? (ifp | EQUATORIAL_FACE_FLAG)
                          : ifp < ifm ? ifp
                                      : ifm + SOUTH_FACE_OFFSET;
    return {face, jm & (nside - 1), nside - (jp & (nside - 1)) - 1};
}

FacePixel polar_face(uint32_t nside, double z, double tt) {
    int ntt = static_cast<int>(tt);
    if (ntt > LAST_FACE_COLUMN) ntt = LAST_FACE_COLUMN;
    const double tp = tt - ntt;
    const double tmp = nside * std::sqrt(CAP_AREA_FACTOR * (1.0 - std::abs(z)));
    const auto last = static_cast<int>(nside) - 1;
    const int jp = std::min(static_cast<int>(tp * tmp), last);
    const int jm = std::min(static_cast<int>((1.0 - tp) * tmp), last);
    if (z >= 0)
        return {static_cast<uint32_t>(ntt),
                static_cast<uint32_t>(last - jm),
                static_cast<uint32_t>(last - jp)};
    return {static_cast<uint32_t>(ntt) + SOUTH_FACE_OFFSET,
            static_cast<uint32_t>(jp), static_cast<uint32_t>(jm)};
}

/// Ring number counted from the north pole, its pixel count / 4 and the
/// shift of its first pixel.
struct Ring {
    double z;
    int nr;
    int kshift;
};

Ring ring_of(int nside, int jr) {
    const double npface = static_cast<double>(nside) * nside;
    if (jr < nside)
        return {1.0 - jr * jr / (CAP_AREA_FACTOR * npface), jr, 0};
    const int nl4 = RINGS_PER_FACE_ROW * nside;
    if (jr > SOUTH_CAP_RING_FACTOR * nside) {
        const int nr = nl4 - jr;
        return {nr * nr / (CAP_AREA_FACTOR * npface) - 1.0, nr, 0};
    }
    return {(2 * nside - jr) * 2.0 / (CAP_AREA_FACTOR * nside), nside,
            (jr - nside) & 1};
}

}  // namespace

uint32_t ang2pix_nest(uint32_t nside, const SphericalAngles& angles) {
    const double z = std::cos(angles.theta);
    double tt = std::fmod(angles.phi, 2.0 * std::numbers::pi);
    if (tt < 0) tt += 2.0 * std::numbers::pi;
    tt /= std::numbers::pi / 2.0;
    const FacePixel f = std::abs(z) <= POLAR_CAP_Z
                            ? equatorial_face(nside, z, tt)
                            : polar_face(nside, z, tt);
    return nest_of(nside, f);
}

SphericalAngles pix2ang_nest(uint32_t nside, uint32_t pixel) {
    const uint32_t npface = nside * nside;
    const uint32_t face = pixel / npface;
    const uint32_t in_face = pixel & (npface - 1);
    const auto ix = static_cast<int>(compress_bits(in_face));
    const auto iy = static_cast<int>(compress_bits(in_face >> 1));
    const int n = static_cast<int>(nside);
    const Ring ring = ring_of(n, FACE_RING[face] * n - ix - iy - 1);
    const int nl4 = RINGS_PER_FACE_ROW * n;
    int jp = (FACE_PHI[face] * ring.nr + ix - iy + 1 + ring.kshift) / 2;
    if (jp > nl4) jp -= nl4;
    if (jp < 1) jp += nl4;
    const double phi =
        (jp - (ring.kshift + 1) * HALF) * (std::numbers::pi / 2.0 / ring.nr);
    return {std::acos(ring.z), phi};
}

}  // namespace ioc::gaia::healpix

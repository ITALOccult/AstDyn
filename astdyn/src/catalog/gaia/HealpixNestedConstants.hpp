#pragma once
/// HEALPix NESTED scheme (Gorski et al. 2005, ApJ 622, 759), as in the
/// reference C library.

namespace ioc::gaia::healpix {

/// Polar caps start where |cos(colatitude)| exceeds 2/3.
inline constexpr double POLAR_CAP_Z = 2.0 / 3.0;
inline constexpr double EQUATORIAL_Z_SCALE = 0.75;
inline constexpr double CAP_AREA_FACTOR = 3.0;
inline constexpr int BASE_PIXELS = 12;
inline constexpr int RINGS_PER_FACE_ROW = 4;
inline constexpr int LAST_FACE_COLUMN = 3;
inline constexpr unsigned SOUTH_FACE_OFFSET = 8;
inline constexpr unsigned EQUATORIAL_FACE_FLAG = 4;
inline constexpr int INDEX_BITS = 16;
/// Rings below 3 NSIDE belong to the south polar cap.
inline constexpr int SOUTH_CAP_RING_FACTOR = 3;
inline constexpr double HALF = 0.5;

/// Ring and longitude of the first pixel of each base face.
inline constexpr int FACE_RING[BASE_PIXELS] = {2, 2, 2, 2, 3, 3,
                                               3, 3, 4, 4, 4, 4};
inline constexpr int FACE_PHI[BASE_PIXELS] = {1, 3, 5, 7, 0, 2,
                                              4, 6, 1, 3, 5, 7};

}  // namespace ioc::gaia::healpix

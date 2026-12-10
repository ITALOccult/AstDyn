/**
 * @file SpkHeliocentricPosition.hpp
 * @brief Heliocentric ecliptic position of a body read from an SPK kernel.
 */
#ifndef ASTDYN_CATALOG_SPK_HELIOCENTRIC_POSITION_HPP
#define ASTDYN_CATALOG_SPK_HELIOCENTRIC_POSITION_HPP

#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/io/SPKReader.hpp"

#include <Eigen/Dense>

namespace astdyn::catalog {

/// NAIF code of the solar-system barycentre.
inline constexpr int NAIF_SOLAR_SYSTEM_BARYCENTER = 0;
/// NAIF code of the Sun.
inline constexpr int NAIF_SUN = 10;

/// A body of an SPK kernel at an epoch, in seconds TDB from J2000.
struct SpkBodyEpoch {
    int naif_id;
    double et_tdb_s;
};

/**
 * @brief Position of the body relative to the Sun, km, ecliptic J2000.
 *
 * SPK states are J2000 EQUATORIAL and relative to the segment's centre:
 * the centres are chained up to the Sun or to the barycentre, and from the
 * barycentre the Sun is subtracted (from the kernel when it has it, else
 * from @p ephem; without either a std::runtime_error is thrown).
 */
[[nodiscard]] Eigen::Vector3d spk_heliocentric_ecliptic_km(
    io::SPKReader& reader, const SpkBodyEpoch& body,
    const ephemeris::PlanetaryEphemeris* ephem);

}  // namespace astdyn::catalog

#endif  // ASTDYN_CATALOG_SPK_HELIOCENTRIC_POSITION_HPP

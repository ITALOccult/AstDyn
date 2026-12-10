#include "astdyn/catalog/SpkHeliocentricPosition.hpp"

#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace astdyn::catalog {

namespace {

bool is_root(int center) {
    return center == NAIF_SUN || center == NAIF_SOLAR_SYSTEM_BARYCENTER;
}

/// Position of the body relative to the Sun or to the barycentre (km,
/// equatorial), and which of the two it ended on.
struct RootedPosition {
    Eigen::Vector3d position_km;
    int root;
};

RootedPosition position_from_root(io::SPKReader& reader,
                                  const SpkBodyEpoch& body) {
    RootedPosition rooted{Eigen::Vector3d::Zero(), body.naif_id};
    while (!is_root(rooted.root)) {
        rooted.position_km += reader.getState(rooted.root, body.et_tdb_s)
                                  .head<SPACE_DIMENSIONS>();
        rooted.root = reader.getCenter(rooted.root);
    }
    return rooted;
}

bool has_body(io::SPKReader& reader, int naif_id) {
    const auto ids = reader.getAvailableIDs();
    return std::find(ids.begin(), ids.end(), naif_id) != ids.end();
}

Eigen::Vector3d sun_from_barycentre_km(
    io::SPKReader& reader, double et_tdb_s,
    const ephemeris::PlanetaryEphemeris* ephem) {
    if (has_body(reader, NAIF_SUN))
        return position_from_root(reader, {NAIF_SUN, et_tdb_s}).position_km;
    if (ephem == nullptr)
        throw std::runtime_error(
            "SPK body relative to the barycentre: the Sun is neither in the "
            "kernel nor in a planetary ephemeris");
    const auto t = time::EpochTDB::from_jd(
        constants::JD2000 + et_tdb_s / constants::SECONDS_PER_DAY);
    return ephem->getSunBarycentricPosition(t).to_eigen_si() /
           constants::METERS_PER_KM;
}

}  // namespace

Eigen::Vector3d spk_heliocentric_ecliptic_km(
    io::SPKReader& reader, const SpkBodyEpoch& body,
    const ephemeris::PlanetaryEphemeris* ephem) {
    auto rooted = position_from_root(reader, body);
    if (rooted.root == NAIF_SOLAR_SYSTEM_BARYCENTER)
        rooted.position_km -=
            sun_from_barycentre_km(reader, body.et_tdb_s, ephem);
    return coordinates::ReferenceFrame::j2000_to_ecliptic() *
           rooted.position_km;
}

}  // namespace astdyn::catalog

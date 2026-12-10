/**
 * @file ReferenceFrame.cpp
 * @brief Run-time frame transformations (FrameType pairs).
 */

#include "astdyn/coordinates/ReferenceFrame.hpp"

#include <array>

namespace astdyn {
namespace coordinates {

namespace {

using RF = ReferenceFrame;

time::EpochUTC utc_of(time::EpochTDB t) {
    return time::EpochUTC::from_mjd(t.mjd());
}

/// A supported frame pair and its rotation at an epoch.
struct FrameLink {
    FrameType from;
    FrameType to;
    Matrix3d (*rotation)(time::EpochTDB);
};

// ICRS <-> ECLIPTIC is a pure obliquity rotation (no frame bias), see
// get_rotation<GCRF, ECLIPJ2000>; the ITRF pairs chain through J2000.
const auto FRAME_LINKS = std::to_array<FrameLink>({
    {FrameType::J2000, FrameType::ICRS,
     [](time::EpochTDB) -> Matrix3d { return RF::j2000_to_icrs(); }},
    {FrameType::ICRS, FrameType::J2000,
     [](time::EpochTDB) -> Matrix3d { return RF::icrs_to_j2000(); }},
    {FrameType::J2000, FrameType::ECLIPTIC,
     [](time::EpochTDB t) -> Matrix3d { return RF::j2000_to_ecliptic(t); }},
    {FrameType::ECLIPTIC, FrameType::J2000,
     [](time::EpochTDB t) -> Matrix3d { return RF::ecliptic_to_j2000(t); }},
    {FrameType::J2000, FrameType::ITRF,
     [](time::EpochTDB t) -> Matrix3d {
         return RF::j2000_to_itrf_simple(utc_of(t));
     }},
    {FrameType::ITRF, FrameType::J2000,
     [](time::EpochTDB t) -> Matrix3d {
         return RF::itrf_to_j2000_simple(utc_of(t));
     }},
    {FrameType::ICRS, FrameType::ECLIPTIC,
     [](time::EpochTDB t) -> Matrix3d { return RF::j2000_to_ecliptic(t); }},
    {FrameType::ECLIPTIC, FrameType::ICRS,
     [](time::EpochTDB t) -> Matrix3d { return RF::ecliptic_to_j2000(t); }},
    {FrameType::ICRS, FrameType::ITRF,
     [](time::EpochTDB t) -> Matrix3d {
         return RF::j2000_to_itrf_simple(utc_of(t)) * RF::icrs_to_j2000();
     }},
    {FrameType::ITRF, FrameType::ICRS,
     [](time::EpochTDB t) -> Matrix3d {
         return RF::j2000_to_icrs() * RF::itrf_to_j2000_simple(utc_of(t));
     }},
    {FrameType::ECLIPTIC, FrameType::ITRF,
     [](time::EpochTDB t) -> Matrix3d {
         return RF::j2000_to_itrf_simple(utc_of(t)) * RF::ecliptic_to_j2000(t);
     }},
    {FrameType::ITRF, FrameType::ECLIPTIC,
     [](time::EpochTDB t) -> Matrix3d {
         return RF::j2000_to_ecliptic(t) * RF::itrf_to_j2000_simple(utc_of(t));
     }},
});

}  // namespace

Matrix3d ReferenceFrame::get_transformation(FrameType from, FrameType to,
                                            time::EpochTDB t) {
    if (from == to) return Matrix3d::Identity();
    for (const FrameLink& link : FRAME_LINKS) {
        if (link.from == from && link.to == to) return link.rotation(t);
    }
    return Matrix3d::Identity();  // MOD, TOD: not supported
}

}  // namespace coordinates
}  // namespace astdyn

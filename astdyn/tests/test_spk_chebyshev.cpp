// Daily Chebyshev segments of a body read from an SPK kernel.
// Needs ASTDYN_ASTEROID_SPK (sb441-n16, which contains (1) Ceres).
#include <gtest/gtest.h>

#include "astdyn/astrometry/SPKChebyshevEphemeris.hpp"
#include "astdyn/io/SPKReader.hpp"

#include <cstdlib>

using namespace astdyn;

namespace {

constexpr int CERES_NAIF_ID = 2000001;

const char* asteroid_kernel() { return std::getenv("ASTDYN_ASTEROID_SPK"); }

astrometry::SPKChebyshevEphemeris ceres_ephemeris(io::SPKReader& reader) {
    return {
        CERES_NAIF_ID,
        reader,
        {time::EpochTDB::from_mjd(61396.0), time::EpochTDB::from_mjd(61402.0)}};
}

}  // namespace

// Every epoch of the window must get the segment whose span contains it: the
// segments are centred on midnight, and an index counted from midnight gave
// the previous day's segment for the first half of each day.
TEST(SPKChebyshevEphemeris, SegmentContainsEpoch) {
    if (!asteroid_kernel()) GTEST_SKIP() << "ASTDYN_ASTEROID_SPK non impostata";
    io::SPKReader reader(asteroid_kernel());
    const auto ephemeris = ceres_ephemeris(reader);
    for (double mjd = 61396.0; mjd <= 61402.0; mjd += 0.125) {
        const double jd = time::EpochTDB::from_mjd(mjd).jd();
        const auto& segment =
            ephemeris.get_segment(time::EpochTDB::from_jd(jd));
        EXPECT_LE(segment.t_start, jd) << "MJD " << mjd;
        EXPECT_GE(segment.t_end, jd) << "MJD " << mjd;
    }
}

// Walking the window segment by segment (jd = t_end, as the occultation
// searches do) must reach the end: it used to get the same segment back
// forever, and the system search never returned.
TEST(SPKChebyshevEphemeris, SegmentWalkReachesWindowEnd) {
    if (!asteroid_kernel()) GTEST_SKIP() << "ASTDYN_ASTEROID_SPK non impostata";
    io::SPKReader reader(asteroid_kernel());
    const auto ephemeris = ceres_ephemeris(reader);
    const double end_jd = ephemeris.end_epoch().jd();
    double jd = ephemeris.start_epoch().jd();
    int steps = 0;
    while (jd < end_jd && steps < 100) {
        jd = ephemeris.get_segment(time::EpochTDB::from_jd(jd)).t_end;
        ++steps;
    }
    EXPECT_GE(jd, end_jd);
    EXPECT_LE(steps, 7);
}

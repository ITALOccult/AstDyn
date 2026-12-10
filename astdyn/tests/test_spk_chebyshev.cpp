// Daily Chebyshev segments of a body read from an SPK kernel.
// Needs ASTDYN_ASTEROID_SPK (sb441-n16, which contains (1) Ceres).
#include <gtest/gtest.h>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/SPKChebyshevEphemeris.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/io/parsers/OrbFitEQ1Parser.hpp"
#include "astdyn/io/SPKReader.hpp"

#include <cmath>
#include <cstdlib>
#include <string>

using namespace astdyn;

namespace {

constexpr int CERES_NAIF_ID = 2000001;

const char* asteroid_kernel() { return std::getenv("ASTDYN_ASTEROID_SPK"); }

astrometry::SPKChebyshevEphemeris ceres_ephemeris(
    io::SPKReader& reader, const AstDynConfig& config = {}) {
    return {
        CERES_NAIF_ID,
        reader,
        {time::EpochTDB::from_mjd(61396.0), time::EpochTDB::from_mjd(61402.0)},
        config};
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

namespace {

physics::KeplerianStateTyped<core::ECLIPJ2000> ceres_astdys_orbit() {
    const auto e = io::parsers::OrbFitEQ1Parser().parse(
        std::string(ASTDYN_TEST_DATA_DIR) +
        "/../../validation/data/astdys/1.eq1");
    return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        e.epoch, {e.semi_major_axis, e.eccentricity,
                  e.inclination * constants::RAD_TO_DEG,
                  e.longitude_asc_node * constants::RAD_TO_DEG,
                  e.argument_perihelion * constants::RAD_TO_DEG,
                  e.mean_anomaly * constants::RAD_TO_DEG});
}

/// The default force model of the IOccultCalc application.
AstDynConfig propagation_config(const char* planets) {
    AstDynConfig config;
    config.verbose = false;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = planets;
    config.integrator_type = IntegratorType::RKF78;
    config.initial_step_size = 0.1;
    config.tolerance = 1e-14;
    auto& forces = config.propagator_settings;
    forces.include_planets = forces.include_moon = forces.include_relativity =
        true;
    forces.include_asteroids = forces.use_default_asteroid_set = true;
    forces.include_earth_j2 = forces.include_sun_j2 = true;
    forces.asteroid_ephemeris_file = asteroid_kernel();
    forces.exclude_asteroids_list = {1};
    return config;
}

}  // namespace

// The kernel gives J2000 EQUATORIAL states, the segment fit expects
// heliocentric ECLIPTIC ones: read as ecliptic, Ceres came out at RA 129.7,
// Dec 60.2 instead of 113.0, 28.4 deg. Against the AstDyS orbit propagated
// to the same epochs the two paths now agree to ~0.13 arcsec (two different
// orbit solutions).
TEST(SPKChebyshevEphemeris, AgreesWithPropagatedOrbit) {
    const char* planets = std::getenv("ASTDYN_EPHEMERIS_PATH");
    if (!asteroid_kernel() || !planets)
        GTEST_SKIP() << "ASTDYN_ASTEROID_SPK o ASTDYN_EPHEMERIS_PATH non "
                        "impostate";
    io::SPKReader reader(asteroid_kernel());
    const auto ephemeris =
        ceres_ephemeris(reader, propagation_config(planets));
    const auto orbit = ceres_astdys_orbit();
    for (double mjd = 61396.0; mjd <= 61402.0; mjd += 1.5) {
        const auto t = time::EpochTDB::from_mjd(mjd);
        const auto [ra_spk, dec_spk, dist_spk] = ephemeris.evaluate(t);
        const auto segment =
            catalog::fit_chebyshev(orbit, t, 1.0, propagation_config(planets));
        const auto [ra, dec, dist] = segment.evaluate_all(t.jd());
        const double cos_dec = std::cos(dec * constants::DEG_TO_RAD);
        EXPECT_NEAR((ra_spk - ra) * cos_dec * 3600.0, 0.0, 1.0) << mjd;
        EXPECT_NEAR((dec_spk - dec) * 3600.0, 0.0, 1.0) << mjd;
        EXPECT_NEAR(dist_spk, dist, 1e-5) << mjd;
    }
}

// The Earth must come from the configured planetary ephemeris: the segments
// used to read a default path (~/.ioccultcalc/ephemerides/de441.bsp or
// ASTDYN_EPHEMERIS_PATH) whatever --ephemeris said, and a search with SPK
// bodies found nothing, without an error, where that file was missing.
TEST(SPKChebyshevEphemeris, UsesConfiguredPlanetaryEphemeris) {
    if (!asteroid_kernel()) GTEST_SKIP() << "ASTDYN_ASTEROID_SPK non impostata";
    io::SPKReader reader(asteroid_kernel());
    AstDynConfig config;
    config.ephemeris_file = "/nonexistent/planets.bsp";
    try {
        (void)ceres_ephemeris(reader, config);
        FAIL() << "the configured ephemeris file was not used";
    } catch (const std::exception& error) {
        EXPECT_NE(std::string(error.what()).find("planets.bsp"),
                  std::string::npos)
            << error.what();
    }
}

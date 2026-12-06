/**
 * @file test_satellite_search_region.cpp
 * @brief Geometry of the satellite search region of a Gaia binary candidate.
 *
 * The checks are exact geometric properties of a circular orbit at a uniform
 * phase, not fitted numbers: a face-on orbit projects onto its own radius; an
 * edge-on orbit whose line of nodes runs across the track gives an arcsine
 * cross-track law, P(|x| > a/2) = 2/3; an isotropic plane gives the uniform law
 * of Archimedes' hat-box theorem, P(|x| > a/2) = 1/2.
 */

#include <gtest/gtest.h>
#include <astdyn/astrometry/SatelliteSearchRegion.hpp>
#include <astdyn/core/Constants.hpp>

#include <cmath>
#include <cstdio>
#include <fstream>

using namespace astdyn;
using namespace astdyn::astrometry::satellite;

namespace {

constexpr double PRIMARY_RADIUS_KM = 10.0;
constexpr double SEPARATION_REL = 3.0;   // orbit radius 30 km
constexpr double ORBIT_RADIUS_KM = PRIMARY_RADIUS_KM * SEPARATION_REL;
constexpr double STATISTICAL_TOLERANCE = 0.01;

/// Star at RA = 0, Dec = 0: east = +y, north = +z. Shadow moving east, so the
/// cross-track direction is north.
EventGeometry event_on_equator() {
    return {Eigen::Vector3d::UnitX(), Eigen::Vector2d(1.0, 0.0), PRIMARY_RADIUS_KM};
}

/// The ecliptic longitude and latitude of an ICRF direction.
std::pair<double, double> icrf_to_ecliptic_deg(const Eigen::Vector3d& icrf) {
    const Eigen::AngleAxisd rotation(-constants::OBLIQUITY_J2000, Eigen::Vector3d::UnitX());
    const Eigen::Vector3d ecliptic = rotation * icrf.normalized();
    return {std::atan2(ecliptic.y(), ecliptic.x()) * constants::RAD_TO_DEG,
            std::asin(ecliptic.z()) * constants::RAD_TO_DEG};
}

SatelliteModel exact_model(const Eigen::Vector3d& pole_icrf) {
    SatelliteModel model;
    const auto [lon_deg, lat_deg] = icrf_to_ecliptic_deg(pole_icrf);
    model.pole_lon_ecl_deg = lon_deg;
    model.pole_lat_ecl_deg = lat_deg;
    model.interval1 = SeparationInterval{SEPARATION_REL, 0.0};
    model.size_ratio1 = 0.3;
    return model;
}

double fraction_beyond_half_radius(const std::vector<OffsetSample>& samples) {
    int beyond = 0;
    for (const auto& s : samples) beyond += std::abs(s.cross_track_km) > 0.5 * ORBIT_RADIUS_KM;
    return static_cast<double>(beyond) / static_cast<double>(samples.size());
}

std::vector<OffsetSample> samples_for(const Eigen::Vector3d& pole_icrf, double isotropic_fraction) {
    RegionOptions options;
    options.sample_count = 100000;
    options.isotropic_fraction = isotropic_fraction;
    return sample_satellite_offsets({exact_model(pole_icrf)}, event_on_equator(), options);
}

} // namespace

TEST(SatelliteSearchRegion, EclipticPoleRotatesByObliquity) {
    const Eigen::Vector3d pole = ecliptic_direction_to_icrf(0.0, 90.0);
    EXPECT_NEAR(pole.x(), 0.0, 1e-15);
    EXPECT_NEAR(pole.y(), -std::sin(constants::OBLIQUITY_J2000), 1e-15);
    EXPECT_NEAR(pole.z(), std::cos(constants::OBLIQUITY_J2000), 1e-15);
}

TEST(SatelliteSearchRegion, FaceOnOrbitProjectsOntoItsRadius) {
    for (const auto& s : samples_for(Eigen::Vector3d::UnitX(), 0.0)) {
        EXPECT_NEAR(std::hypot(s.xi_km, s.eta_km), ORBIT_RADIUS_KM, 1e-9);
        EXPECT_NEAR(s.satellite_radius_km, 3.0, 1e-12);
    }
}

TEST(SatelliteSearchRegion, EdgeOnOrbitAcrossTrackFollowsArcsineLaw) {
    const auto samples = samples_for(Eigen::Vector3d::UnitY(), 0.0);
    for (const auto& s : samples) EXPECT_NEAR(s.xi_km, 0.0, 1e-9);
    EXPECT_NEAR(fraction_beyond_half_radius(samples), 2.0 / 3.0, STATISTICAL_TOLERANCE);
}

TEST(SatelliteSearchRegion, IsotropicPlaneGivesUniformCrossTrack) {
    const auto samples = samples_for(Eigen::Vector3d::UnitY(), 1.0);
    EXPECT_NEAR(fraction_beyond_half_radius(samples), 0.5, STATISTICAL_TOLERANCE);
    const auto summary = summarize_region(samples);
    EXPECT_NEAR(summary.cross_track_95_km, 0.9545 * ORBIT_RADIUS_KM, 0.02 * ORBIT_RADIUS_KM);
}

TEST(SatelliteSearchRegion, MissingPoleFallsBackToRandomPlane) {
    // 225 of the 719 DR4 rows have no pole: those orbits must be isotropic,
    // whatever the isotropic fraction asked for.
    SatelliteModel model = exact_model(Eigen::Vector3d::UnitY());
    model.pole_lon_ecl_deg.reset();
    model.pole_lat_ecl_deg.reset();
    RegionOptions options;
    options.sample_count = 100000;
    options.isotropic_fraction = 0.0;
    const auto samples = sample_satellite_offsets({model}, event_on_equator(), options);
    EXPECT_NEAR(fraction_beyond_half_radius(samples), 0.5, STATISTICAL_TOLERANCE);
}

TEST(SatelliteSearchRegion, PrimaryPathSigmaWidensTheBand) {
    RegionOptions options;
    options.sample_count = 50000;
    options.isotropic_fraction = 0.0;
    options.primary_path_sigma_km = 10.0;
    const auto samples = sample_satellite_offsets({exact_model(Eigen::Vector3d::UnitX())},
                                                  event_on_equator(), options);
    EXPECT_GT(summarize_region(samples).cross_track_max_km, ORBIT_RADIUS_KM + 10.0);
}

TEST(SatelliteSearchRegion, TwoSizeSolutionsAreKeptApart) {
    SatelliteModel model = exact_model(Eigen::Vector3d::UnitX());
    model.interval2 = SeparationInterval{2.0, 0.0};
    model.size_ratio2 = 0.8;
    RegionOptions options;
    options.sample_count = 20000;
    const auto samples = sample_satellite_offsets({model}, event_on_equator(), options);
    for (const auto& s : samples_of_interval(samples, 2)) EXPECT_NEAR(s.satellite_radius_km, 8.0, 1e-12);
    for (const auto& s : samples_of_interval(samples, 1)) EXPECT_NEAR(s.satellite_radius_km, 3.0, 1e-12);
    EXPECT_NEAR(static_cast<double>(samples_of_interval(samples, 2).size()) / samples.size(), 0.5, 0.02);
}

TEST(SatelliteSearchRegion, SeparationStaysWithinPublishedBounds) {
    SatelliteModel model = exact_model(Eigen::Vector3d::UnitZ());
    model.interval1 = SeparationInterval{3.0, 2.0};
    model.min_rel_separation = 2.5;
    model.max_rel_separation = 3.5;
    RegionOptions options;
    options.sample_count = 20000;
    for (const auto& s : sample_satellite_offsets({model}, event_on_equator(), options)) {
        const double radial_km = std::hypot(s.xi_km, s.eta_km);
        EXPECT_LE(radial_km, 3.5 * PRIMARY_RADIUS_KM + 1e-9);
    }
}

TEST(SatelliteSearchRegion, ChordWidthShrinksWithMinimumChord) {
    EXPECT_NEAR(effective_chord_width_km(1.0, 0.0), 2.0, 1e-15);
    EXPECT_NEAR(effective_chord_width_km(1.0, 1.2), 1.6, 1e-12);
    EXPECT_EQ(effective_chord_width_km(0.1, 0.34), 0.0);
}

TEST(SatelliteSearchRegion, StationsCoverUniformBandInProportion) {
    const auto samples = samples_for(Eigen::Vector3d::UnitY(), 1.0);
    const double chord_km = 6.0;   // 10% of the 60 km band
    const auto slots = recommend_stations(samples, 3, chord_km);
    ASSERT_EQ(slots.size(), 3u);
    EXPECT_NEAR(slots.back().cumulative_probability, 0.3, 0.02);
    for (std::size_t i = 1; i < slots.size(); ++i) {
        EXPECT_GE(std::abs(slots[i].cross_track_km - slots[0].cross_track_km), chord_km - 1e-9);
    }
}

TEST(SatelliteSearchRegion, ReadsTapCsvWithEmptyFields) {
    const std::string path = ::testing::TempDir() + "phys_model.csv";
    {
        std::ofstream out(path);
        out << "source_id,model_number,number_mp,pole_long,pole_lat,weight,rel_separation1,"
               "rel_separation1_error,rel_separation2,rel_separation2_error,min_rel_separation,"
               "max_rel_separation,k1,k2\n"
            << "1,1,4337,100.0,-20.0,2,4.0,0.5,,,3.0,5.0,0.3,\n";
    }
    const auto models = read_satellite_models_csv(path);
    ASSERT_EQ(models.size(), 1u);
    EXPECT_EQ(models[0].number_mp, 4337);
    EXPECT_EQ(models[0].weight, 2);
    ASSERT_TRUE(models[0].interval1.has_value());
    EXPECT_FALSE(models[0].interval2.has_value());
    EXPECT_FALSE(models[0].size_ratio2.has_value());
    std::remove(path.c_str());
}

// ---------------------------------------------------------------------------
// Real data: (4337) Arecibo, the one Gaia DR4 candidate whose mutual orbit is
// published. The DR4 row (tests/data/gaia_dr4_satellite_4337.csv) was queried
// from gaiadr4.astrometric_satellite_phys_model on 2026-12-06; the primary
// radius 9.873 km is DR4's own (astrometric_satellite_detections.radius). The
// orbit from Gaia astrometry plus two occultations (Liu et al. 2024, A&A 688,
// L23) has a = 46.8 km. These tests pin down how far the DR4 band is from it,
// so that any change to the sampling shows up.
// ---------------------------------------------------------------------------
namespace {

constexpr double ARECIBO_RADIUS_KM = 9.873;
constexpr double ARECIBO_ORBIT_KM = 46.8;

double fraction_with_orbit_inside(double sigma_scale) {
    const auto models = read_satellite_models_csv(std::string(ASTDYN_TEST_DATA_DIR) +
                                                  "/gaia_dr4_satellite_4337.csv");
    RegionOptions options;
    options.sample_count = 200000;
    options.separation_sigma_scale = sigma_scale;
    EventGeometry event = event_on_equator();
    event.primary_radius_km = ARECIBO_RADIUS_KM;
    int inside = 0;
    const auto samples = sample_satellite_offsets(models, event, options);
    for (const auto& s : samples) inside += s.orbit_radius_km <= ARECIBO_ORBIT_KM;
    return static_cast<double>(inside) / static_cast<double>(samples.size());
}

} // namespace

TEST(SatelliteSearchRegionArecibo, PublishedSeparationLiesInTheDr4Tail) {
    // 46.8 km = 4.74 primary radii: 2.36 sigma below interval 1 (7.85 +/- 1.32)
    // and 2.35 sigma below interval 2 (8.45 +/- 1.58), each about 0.9%.
    EXPECT_NEAR(fraction_with_orbit_inside(1.0), 0.0093, 0.002);
}

TEST(SatelliteSearchRegionArecibo, DoublingTheSigmaBringsItInside) {
    // With sigma x2 the same point is at about 1.18 sigma: about 12%.
    EXPECT_NEAR(fraction_with_orbit_inside(2.0), 0.12, 0.01);
}

TEST(SatelliteSearchRegionArecibo, RecommendedChordsNeverOverlap) {
    // On the real Arecibo band the first greedy version put two 15.16 km
    // chords 3.4 km apart (+14.05 and +17.45 km).
    const auto models = read_satellite_models_csv(std::string(ASTDYN_TEST_DATA_DIR) +
                                                  "/gaia_dr4_satellite_4337.csv");
    RegionOptions options;
    options.separation_sigma_scale = 2.0;
    EventGeometry event = event_on_equator();
    event.primary_radius_km = ARECIBO_RADIUS_KM;
    const double chord_km = 15.16;
    const auto slots = recommend_stations(sample_satellite_offsets(models, event, options), 10, chord_km);
    ASSERT_EQ(slots.size(), 10u);
    for (std::size_t i = 0; i < slots.size(); ++i)
        for (std::size_t j = i + 1; j < slots.size(); ++j)
            EXPECT_GE(std::abs(slots[i].cross_track_km - slots[j].cross_track_km), chord_km - 1e-9);
}

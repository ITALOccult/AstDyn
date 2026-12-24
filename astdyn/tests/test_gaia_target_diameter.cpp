/**
 * @file test_gaia_target_diameter.cpp
 * @brief The diameter that puts the Gaia places at the photocentre reaches
 *        every path of the fit, from one source, and without a measurement
 *        nothing is moved.
 */
#include <gtest/gtest.h>
#include <sqlite3.h>

#include <astdyn/AstDynEngine.hpp>
#include <astdyn/FitProfile.hpp>
#include <astdyn/GaiaTargetDiameter.hpp>
#include <astdyn/coordinates/ReferenceFrame.hpp>
#include <astdyn/ephemeris/DE441Provider.hpp>
#include <astdyn/io/OccultationJSONIO.hpp>
#include <astdyn/observations/GaiaSSOReader.hpp>
#include <astdyn/orbit_determination/ResidualAnalysis.hpp>
#include <astdyn/pipeline/AsteroidPhysics.hpp>
#include <astdyn/pipeline/Orbit.hpp>
#include <astdyn/pipeline/OrbitPublication.hpp>
#include <astdyn/propagation/OrbitalElements.hpp>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>

#include "scoped_environment.hpp"
#include "unique_temp_folder.hpp"

using namespace astdyn;
namespace fs = std::filesystem;

namespace {

/// (2797) Teucer in SBDB: 89.43 km; (1111) Reinmuthia: only H.
constexpr double TEUCER_KM = 89.43;
constexpr double GIVEN_KM = 100.0;
const std::string DATA = ASTDYN_TEST_DATA_DIR;

const char* ephemeris_path() { return std::getenv("ASTDYN_EPHEMERIS_PATH"); }

/// A home directory with an allnum.db of two asteroids, one measured.
class GaiaTarget : public ::testing::Test {
protected:
    GaiaTarget()
        : folder(astdyn::testing::unique_temp_folder("target")),
          home("HOME", folder.string()) {
        fs::create_directories(folder / ".ioccultcalc/database");
        write_catalogue((folder / ".ioccultcalc/database/allnum.db").string());
    }
    ~GaiaTarget() override { fs::remove_all(folder); }

    static void write_catalogue(const std::string& path) {
        sqlite3* db = nullptr;
        ASSERT_EQ(sqlite3_open(path.c_str(), &db), SQLITE_OK);
        sqlite3_exec(db,
                     "CREATE TABLE allnum_asteroids (number INTEGER, name "
                     "TEXT, diameter_km REAL, diameter_sigma_km REAL, "
                     "diameter_source TEXT);"
                     "INSERT INTO allnum_asteroids VALUES "
                     "(2797,'(2797) Teucer',89.43,0.76,'JPL'),"
                     "(1111,'(1111) Reinmuthia',31.1548,NULL,'H+albedo 0.10');",
                     nullptr, nullptr, nullptr);
        sqlite3_close(db);
    }

    /// 2797.rwo without observations and its Gaia FPR file beside it.
    std::string gaia_only_rwo() const {
        const std::string rwo = (folder / "2797.rwo").string();
        std::ofstream(rwo) << "version =   2\nerrmod  = 'fcct14'\n"
                              "END_OF_HEADER\n";
        fs::copy_file(DATA + "/2797_gaia_fpr.csv",
                      folder / "2797_gaia_fpr.csv",
                      fs::copy_options::overwrite_existing);
        return rwo;
    }

    fs::path folder;
    astdyn::testing::ScopedEnvironment home;
};

std::vector<observations::OpticalObservation> gaia_observations(
    const std::string& designation = "2797") {
    auto all = observations::read_gaia_sso_csv(DATA + "/2797_gaia_fpr.csv");
    for (auto& observation : all) observation.object_designation = designation;
    return all;
}

AstDynConfig fit_config() {
    AstDynConfig config;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = ephemeris_path();
    config.integrator_type = IntegratorType::RKF78;
    config.fit_gaia_fpr = GaiaFprSource::COMPANION;
    config.verbose = false;
    return config;
}

AstDynConfig given(double diameter_km) {
    AstDynConfig config = fit_config();
    config.fit_target_diameter_km = diameter_km;
    return config;
}

AstDynConfig without_photocentre() {
    AstDynConfig config = fit_config();
    config.fit_gaia_photocentre = false;
    return config;
}

pipeline::LoadedOrbit teucer() {
    return pipeline::load_orbit_eq1(DATA + "/cli/2797.eq1");
}

OrbitDeterminationResult engine_fit(const AstDynConfig& config,
                                    const std::string& designation) {
    AstDynEngine engine;
    engine.set_config(config);
    engine.set_initial_orbit(teucer().elements);
    for (const auto& observation : gaia_observations(designation))
        engine.add_observation(observation);
    return engine.fit_orbit();
}

double axis_km(const OrbitDeterminationResult& fit) {
    return fit.orbit.a.to_au() * constants::AU;
}

bool has_ephemeris() {
    return ephemeris_path() && std::ifstream(ephemeris_path()).good();
}

}  // namespace

TEST_F(GaiaTarget, GivenDiameterFirstThenTheMeasuredOne) {
    AstDynConfig config;
    const auto measured = gaia_target_diameter(config, gaia_observations());
    EXPECT_TRUE(measured.is_wanted);
    EXPECT_DOUBLE_EQ(measured.diameter_km, TEUCER_KM);
    config.fit_target_diameter_km = GIVEN_KM;
    EXPECT_DOUBLE_EQ(
        gaia_target_diameter(config, gaia_observations()).diameter_km,
        GIVEN_KM);
    EXPECT_DOUBLE_EQ(gaia_photocentre_radius_m(config, gaia_observations()),
                     GIVEN_KM * 500.0);
}

TEST_F(GaiaTarget, EstimateFromHIsNotADiameter) {
    for (const char* number : {"1111", "999999", ""}) {
        const auto target =
            gaia_target_diameter(AstDynConfig{}, gaia_observations(number));
        EXPECT_TRUE(target.is_missing) << number;
        EXPECT_EQ(target.diameter_km, 0.0) << number;
    }
}

TEST_F(GaiaTarget, NotWantedInLegacyNorWithoutGaia) {
    AstDynConfig legacy;
    apply_fit_profile(FitProfile::LEGACY, legacy);
    legacy.fit_target_diameter_km = GIVEN_KM;
    EXPECT_FALSE(gaia_target_diameter(legacy, gaia_observations()).is_wanted);
    EXPECT_EQ(gaia_photocentre_radius_m(legacy, gaia_observations()), 0.0);
    EXPECT_FALSE(gaia_target_diameter(AstDynConfig{}, {}).is_wanted);
}

TEST_F(GaiaTarget, CatalogueWrittenLaterIsRead) {
    const auto later = folder / "later";
    const astdyn::testing::ScopedEnvironment other("HOME", later.string());
    EXPECT_EQ(pipeline::catalog_asteroid_diameter("2797").first, 0.0);
    fs::create_directories(later / ".ioccultcalc/database");
    write_catalogue((later / ".ioccultcalc/database/allnum.db").string());
    EXPECT_DOUBLE_EQ(pipeline::catalog_asteroid_diameter("2797").first,
                     TEUCER_KM);
}

TEST_F(GaiaTarget, EngineFitFindsItByItself) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto found = engine_fit(fit_config(), "2797");
    ASSERT_TRUE(found.converged);
    EXPECT_DOUBLE_EQ(found.gaia_target.diameter_km, TEUCER_KM);
    EXPECT_EQ(axis_km(found), axis_km(engine_fit(given(TEUCER_KM), "2797")));
    const auto off = engine_fit(without_photocentre(), "2797");
    EXPECT_GT(std::abs(axis_km(found) - axis_km(off)), 1e-3);
    const auto unmeasured = engine_fit(fit_config(), "1111");
    EXPECT_TRUE(unmeasured.gaia_target.is_missing);
    EXPECT_EQ(axis_km(unmeasured), axis_km(off));
}

TEST_F(GaiaTarget, PipelineFitUsesAndReportsIt) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const std::string rwo = gaia_only_rwo();
    const auto fitted =
        pipeline::fitted_or_given_orbit(teucer(), rwo, fit_config());
    ASSERT_TRUE(fitted.fit.is_fitted) << fitted.fit.fit_failure;
    EXPECT_DOUBLE_EQ(fitted.fit.gaia_photocentre_diameter_km, TEUCER_KM);
    EXPECT_FALSE(fitted.fit.is_gaia_diameter_missing);
    const auto same = pipeline::refine_orbit(teucer(), rwo, given(TEUCER_KM));
    ASSERT_TRUE(same.has_value());
    EXPECT_EQ(fitted.elements.a.to_au(), same->elements.a.to_au());
    EXPECT_NE(pipeline::fit_summary(fitted.fit)
                  .find("Gaia photocentre for 89.4 km"),
              std::string::npos);
}

TEST_F(GaiaTarget, PipelineFitSaysWhenItIsMissing) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const std::string rwo = gaia_only_rwo();
    const astdyn::testing::ScopedEnvironment empty_home(
        "HOME", (folder / "empty").string());
    const auto fitted =
        pipeline::fitted_or_given_orbit(teucer(), rwo, fit_config());
    ASSERT_TRUE(fitted.fit.is_fitted) << fitted.fit.fit_failure;
    EXPECT_TRUE(fitted.fit.is_gaia_diameter_missing);
    const auto off =
        pipeline::refine_orbit(teucer(), rwo, without_photocentre());
    ASSERT_TRUE(off.has_value());
    EXPECT_EQ(fitted.elements.a.to_au(), off->elements.a.to_au());
    EXPECT_FALSE(off->fit.is_gaia_diameter_missing);
    EXPECT_NE(pipeline::fit_summary(fitted.fit)
                  .find("Gaia photocentre no (diameter not measured)"),
              std::string::npos);
}

TEST_F(GaiaTarget, AnalyzeOrbitUsesThePlacesOfTheFit) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto fit = engine_fit(fit_config(), "2797");
    const auto ecliptic =
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(fit.orbit);
    using coordinates::ReferenceFrame;
    const physics::CartesianStateTyped<core::GCRF> state(
        ecliptic.epoch,
        ReferenceFrame::transform_pos<core::ECLIPJ2000, core::GCRF>(
            ecliptic.position, ecliptic.epoch),
        ReferenceFrame::transform_vel<core::ECLIPJ2000, core::GCRF>(
            ecliptic.position, ecliptic.velocity, ecliptic.epoch),
        ecliptic.gm);
    const auto propagator = std::make_shared<propagation::Propagator>(
        std::make_shared<propagation::RKF78Integrator>(0.1, 1e-12),
        std::make_shared<ephemeris::PlanetaryEphemeris>(
            std::make_shared<ephemeris::DE441Provider>(ephemeris_path())),
        AstDynConfig{}.propagator_settings);
    const auto rms = [&](const AstDynConfig& config) {
        return orbit_determination::ResidualAnalysis::analyze_orbit(
                   state, gaia_observations(), propagator, config)
            .rms_total;
    };
    EXPECT_EQ(rms(fit_config()), rms(given(TEUCER_KM)));
    EXPECT_NE(rms(fit_config()), rms(without_photocentre()));
}

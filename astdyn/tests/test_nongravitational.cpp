/**
 * @file test_nongravitational.cpp
 * @brief Non-gravitational accelerations of ForceField against their analytic values.
 *
 * Only the selected term is switched on (no planets, no relativity, no J2), so the
 * total acceleration minus the solar term is the term under test. The solar term is
 * ~3e-4 AU/d^2, so its rounding (~1e-20) limits the check to ~1e-7 relative.
 */
#include <gtest/gtest.h>
#include <astdyn/propagation/ForceField.hpp>
#include <astdyn/core/Constants.hpp>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

using namespace astdyn;

namespace {

propagation::PropagatorSettings bare_settings() {
    propagation::PropagatorSettings settings;
    settings.include_planets = false;
    settings.include_moon = false;
    settings.include_asteroids = false;
    settings.include_relativity = false;
    settings.include_sun_j2 = false;
    settings.include_earth_j2 = false;
    return settings;
}

Eigen::Vector3d extra_acceleration(const propagation::PropagatorSettings& settings,
                                   const Eigen::Vector3d& pos_au, const Eigen::Vector3d& vel_au_d) {
    const propagation::ForceField field(settings);
    const auto t = time::EpochTDB::from_mjd(61200.0);
    const Eigen::Vector3d central = -settings.central_body_gm * pos_au / std::pow(pos_au.norm(), 3);
    return field.total_acceleration(t, pos_au, vel_au_d) - central;
}

constexpr double MS2_TO_AU_D2 = constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY / (constants::AU * 1000.0);

} // namespace

TEST(Nongravitational, RadiationPressureAtOneAU) {
    auto settings = bare_settings();
    settings.include_radiation_pressure = true;
    settings.srp_area_to_mass_m2_kg = 2.635943157E-6;   // (101955) Bennu, JPL SBDB solution 118
    settings.srp_reflectivity_coefficient = 1.0;
    const Eigen::Vector3d pos_au(1.0, 0.0, 0.0);
    const Eigen::Vector3d acc = extra_acceleration(settings, pos_au, Eigen::Vector3d(0.0, 0.0172, 0.0));
    // 1361 W/m^2 / c * A/m, radial and away from the Sun
    const double expected_m_s2 = 1361.0 / 299792458.0 * 2.635943157E-6;
    EXPECT_NEAR(acc.x() / (expected_m_s2 * MS2_TO_AU_D2), 1.0, 1e-7);
    EXPECT_NEAR(acc.y(), 0.0, 1e-19);
    EXPECT_NEAR(acc.z(), 0.0, 1e-19);
}

TEST(Nongravitational, RadiationPressureScalesAsInverseSquareAndCr) {
    auto settings = bare_settings();
    settings.include_radiation_pressure = true;
    settings.srp_area_to_mass_m2_kg = 1e-3;
    const Eigen::Vector3d v(0.0, 0.01, 0.0);
    const double at_1au = extra_acceleration(settings, Eigen::Vector3d(1.0, 0.0, 0.0), v).norm();
    const double at_2au = extra_acceleration(settings, Eigen::Vector3d(0.0, 2.0, 0.0), Eigen::Vector3d(-0.01, 0.0, 0.0)).norm();
    EXPECT_NEAR(at_2au / at_1au, 0.25, 1e-7);
    settings.srp_reflectivity_coefficient = 1.15;
    const double reflective = extra_acceleration(settings, Eigen::Vector3d(1.0, 0.0, 0.0), v).norm();
    EXPECT_NEAR(reflective / at_1au, 1.15, 1e-7);
}

TEST(Nongravitational, MarsdenComponentsAlongRTN) {
    auto settings = bare_settings();
    settings.include_yarkovsky = true;
    settings.yarkovsky_a1 = 1e-12;
    settings.yarkovsky_a2 = -2e-13;
    settings.yarkovsky_a3 = 3e-14;
    // r along x at 2 AU, motion along +y: r_hat = x, t_hat = y, n_hat = z; g = (1/2)^2
    const Eigen::Vector3d acc = extra_acceleration(settings, Eigen::Vector3d(2.0, 0.0, 0.0), Eigen::Vector3d(0.0, 0.01, 0.0));
    EXPECT_NEAR(acc.x(), 0.25 * 1e-12, 1e-19);
    EXPECT_NEAR(acc.y(), 0.25 * -2e-13, 1e-19);
    EXPECT_NEAR(acc.z(), 0.25 * 3e-14, 1e-19);
}

TEST(Nongravitational, CometLawOfHorizonsManual) {
    // Default comet constants of the Horizons manual (R0 = 2.808 AU, ALN = 0.1112620426,
    // NM = 2.15, NN = 5.093, NK = 4.6142): g(R0) = ALN * 2^-NK, and g(1 AU) = 1 by construction.
    auto settings = bare_settings();
    settings.include_yarkovsky = true;
    settings.yarkovsky_a1 = 1e-8;
    settings.nongrav_r0_au = 2.808;
    settings.nongrav_aln = 0.1112620426;
    settings.nongrav_nm = 2.15;
    settings.nongrav_nn = 5.093;
    settings.nongrav_nk = 4.6142;
    const Eigen::Vector3d v(0.0, 0.01, 0.0);
    const double at_1au = extra_acceleration(settings, Eigen::Vector3d(1.0, 0.0, 0.0), v).x();
    EXPECT_NEAR(at_1au / 1e-8, 1.0, 1e-4);
    const double at_r0 = extra_acceleration(settings, Eigen::Vector3d(2.808, 0.0, 0.0), v).x();
    EXPECT_NEAR(at_r0 / 1e-8, 0.1112620426 * std::pow(2.0, -4.6142), 1e-12);
}

// The YAML file written by the IOccultCalc app ("Save configuration", example of
// the Bennu radiation-pressure check) is read by the library with the same keys.
#include <astdyn/AstDynEngine.hpp>
#include "test_data_path.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>

namespace {
void replace_text(std::string& text, const std::string& from, const std::string& to) {
    if (const auto at = text.find(from); at != std::string::npos) text.replace(at, from.size(), to);
}

// load_config opens the SPK files it names: the neutral paths of the fixture are replaced
// with the local ephemerides given by ASTDYN_EPHEMERIS_PATH and ASTDYN_ASTEROID_SPK.
std::string app_configuration_with_local_ephemerides() {
    const std::string fixture_path = astdyn::testing::test_data_file("app_config_bennu.yaml");
    const char* planets_path = std::getenv("ASTDYN_EPHEMERIS_PATH");
    const char* asteroids_path = std::getenv("ASTDYN_ASTEROID_SPK");
    if (fixture_path.empty() || !planets_path || !asteroids_path) return {};
    std::stringstream buffer;
    buffer << std::ifstream(fixture_path).rdbuf();
    std::string text = buffer.str();
    replace_text(text, "ephemerides/de440_full.bsp", planets_path);
    replace_text(text, "ephemerides/sb441-n16.bsp", asteroids_path);
    // temp_directory_path: TMPDIR on POSIX, %TEMP% on Windows, where /tmp
    // does not exist for a native program.
    const std::string path = (std::filesystem::temp_directory_path() /
                              "astdyn_app_config_test.yaml").string();
    std::ofstream(path) << text;
    return path;
}
}  // namespace

TEST(Nongravitational, LibraryReadsTheAppConfigurationFile) {
    const std::string config_path = app_configuration_with_local_ephemerides();
    if (config_path.empty()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH e ASTDYN_ASTEROID_SPK non impostate";
    AstDynEngine engine;
    engine.load_config(config_path);
    std::remove(config_path.c_str());
    const auto& cfg = engine.config();
    const auto& s = cfg.propagator_settings;
    EXPECT_EQ(cfg.integrator_type, IntegratorType::RKF78);
    EXPECT_DOUBLE_EQ(cfg.tolerance, 1e-12);
    EXPECT_DOUBLE_EQ(cfg.initial_step_size, 0.1);
    EXPECT_TRUE(s.include_planets);
    EXPECT_TRUE(s.include_moon);
    EXPECT_TRUE(s.include_asteroids);
    EXPECT_TRUE(s.include_relativity);
    EXPECT_TRUE(s.include_earth_j2);
    EXPECT_TRUE(s.include_sun_j2);
    EXPECT_FALSE(s.include_yarkovsky);
    EXPECT_TRUE(s.include_radiation_pressure);
    EXPECT_DOUBLE_EQ(s.srp_area_to_mass_m2_kg, 2.635943157e-6);
    EXPECT_DOUBLE_EQ(s.srp_reflectivity_coefficient, 1.0);
    EXPECT_DOUBLE_EQ(cfg.occultation_settings.max_mag_star, 14.0);
    EXPECT_DOUBLE_EQ(cfg.occultation_settings.min_sun_altitude, -6.0);
    EXPECT_DOUBLE_EQ(cfg.occultation_settings.min_moon_dist, 3.0);
    EXPECT_EQ(cfg.asteroid_ephemeris_file.find("sb441-n16.bsp") != std::string::npos, true);
}

// Arc of the orbit fit: canonical key diffcorr.window_days (days), diffcorr.obs_years
// (years) still read; window_days wins when both are present.
namespace {
double fit_years_from(const std::string& yaml_text) {
    // Not $TMPDIR or /tmp: under MSYS2 they are POSIX paths a Windows program cannot open.
    const std::string path =
        (std::filesystem::temp_directory_path() / "astdyn_fit_window_test.yaml").string();
    { std::ofstream(path) << yaml_text; }
    AstDynEngine engine;
    engine.load_config(path);
    std::remove(path.c_str());
    return engine.config().fit_obs_years;
}
} // namespace

TEST(ConfigKeys, FitWindowDaysIsCanonicalObsYearsStillRead) {
    EXPECT_DOUBLE_EQ(fit_years_from("verbose: false\ndiffcorr:\n  window_days: 3652.5\n"), 10.0);
    EXPECT_DOUBLE_EQ(fit_years_from("verbose: false\ndiffcorr:\n  obs_years: 3.0\n"), 3.0);
    EXPECT_DOUBLE_EQ(fit_years_from("verbose: false\ndiffcorr:\n  obs_years: 3.0\n  window_days: 730.5\n"), 2.0);
}

// The limit on the Sun: the same with and without a file, and removable.
namespace {
double sun_limit_from(const std::string& yaml_text) {
    const std::string path =
        (std::filesystem::temp_directory_path() / "astdyn_sun_limit_test.yaml").string();
    { std::ofstream(path) << yaml_text; }
    AstDynEngine engine;
    engine.load_config(path);
    std::remove(path.c_str());
    return engine.config().occultation_settings.min_sun_altitude;
}
} // namespace

TEST(ConfigKeys, SunLimitIsTheSameWithAndWithoutAFile) {
    EXPECT_DOUBLE_EQ(AstDynEngine().config().occultation_settings.min_sun_altitude, -6.0);
    EXPECT_DOUBLE_EQ(sun_limit_from("verbose: false\n"), -6.0);
    EXPECT_DOUBLE_EQ(sun_limit_from("verbose: false\noccultation:\n  min_sun_alt: -12\n"), -12.0);
}

TEST(ConfigKeys, SunLimitCanBeRemoved) {
    for (const std::string word : {"none", "off", "false"})
        EXPECT_DOUBLE_EQ(sun_limit_from("verbose: false\noccultation:\n  min_sun_alt: " + word + "\n"), 90.0) << word;
}

TEST(ConfigKeys, UnreadableSunLimitIsAnError) {
    EXPECT_THROW(sun_limit_from("verbose: false\noccultation:\n  min_sun_alt: dark\n"), std::invalid_argument);
}

// ADES uncertainties of the newer MPC observations: off unless asked.
TEST(ConfigKeys, ReportedUncertaintiesAreOffByDefault) {
    const auto path = (std::filesystem::temp_directory_path() /
                       "astdyn_reported_uncertainties_test.yaml")
                          .string();
    AstDynEngine engine;
    EXPECT_FALSE(engine.config().fit_use_reported_uncertainties);
    { std::ofstream(path) << "verbose: false\ndiffcorr:\n  reported_uncertainties: true\n"; }
    engine.load_config(path);
    std::remove(path.c_str());
    EXPECT_TRUE(engine.config().fit_use_reported_uncertainties);
}

// The station weight table is off by default; its factor defaults to 3.
TEST(ConfigKeys, StationWeightTableIsOffWithFactorThree) {
    const auto path = (std::filesystem::temp_directory_path() /
                       "astdyn_station_table_test.yaml")
                          .string();
    AstDynEngine engine;
    EXPECT_TRUE(engine.config().fit_station_weight_table.empty());
    EXPECT_EQ(engine.config().fit_station_weight_table_factor, 3.0);
    {
        std::ofstream(path) << "verbose: false\ndiffcorr:\n"
                               "  station_weight_table: w.txt\n"
                               "  station_weight_table_factor: 2.5\n";
    }
    engine.load_config(path);
    std::remove(path.c_str());
    EXPECT_EQ(engine.config().fit_station_weight_table, "w.txt");
    EXPECT_EQ(engine.config().fit_station_weight_table_factor, 2.5);
}

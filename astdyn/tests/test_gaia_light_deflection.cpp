/**
 * @file test_gaia_light_deflection.cpp
 * @brief Solar deflection of the computed Gaia positions
 *        (diffcorr.gaia_light_deflection): ERFA values, the observations it
 *        applies to, and the Gaia FPR positions of (2797) Teucer.
 */
#include <gtest/gtest.h>

#include <astdyn/AstDynEngine.hpp>
#include <astdyn/astrometry/AstrometricCorrections.hpp>
#include <astdyn/coordinates/ReferenceFrame.hpp>
#include <astdyn/observations/GaiaSSOReader.hpp>
#include <astdyn/orbit_determination/Residuals.hpp>
#include <cmath>
#include <cstdlib>
#include <fstream>

using namespace astdyn;

namespace {

constexpr double AU_M = 149597870700.0;
constexpr double DEG = M_PI / 180.0;
constexpr double MAS_PER_RAD = 206264806.247;

/// erfa.ld (pyERFA 2.0) for an observer 1 au from the Sun.
struct ErfaCase {
    double elongation_deg;
    double distance_au;
    double shift_mas;
};

const char* ephemeris_path() { return std::getenv("ASTDYN_EPHEMERIS_PATH"); }

/// (2797) Teucer from JPL Horizons, heliocentric ICRF: an orbit that is not
/// ours, fitted with the deflection.
physics::KeplerianStateTyped<core::ECLIPJ2000> teucer_jpl_orbit() {
    using coordinates::ReferenceFrame;
    Eigen::Vector<double, 6> state;
    state << 4.746773508529540E+00, -6.410315568906064E-01,
        -2.525237085556942E+00, 1.901808583573402E-03, 6.239316915631340E-03,
        2.966899822885154E-03;
    const auto gcrf = physics::CartesianStateTyped<core::GCRF>::from_au_aud(
        time::EpochTDB::from_mjd(58850.0), state,
        physics::GravitationalParameter::sun());
    return propagation::cartesian_to_keplerian<core::ECLIPJ2000>(
        physics::CartesianStateTyped<core::ECLIPJ2000>(
            gcrf.epoch,
            ReferenceFrame::transform_pos<core::GCRF, core::ECLIPJ2000>(
                gcrf.position),
            ReferenceFrame::transform_vel<core::GCRF, core::ECLIPJ2000>(
                gcrf.position, gcrf.velocity),
            gcrf.gm));
}

std::vector<orbit_determination::ObservationResidual> teucer_residuals(
    bool is_deflected, const std::string& station,
    double photocentre_diameter_km = 0.0) {
    AstDynConfig config;
    config.ephemeris_type = EphemerisType::DE441;
    config.ephemeris_file = ephemeris_path();
    config.integrator_type = IntegratorType::RKF78;
    config.verbose = false;
    config.fit_gaia_light_deflection = is_deflected;
    config.fit_gaia_photocentre = photocentre_diameter_km > 0.0;
    config.fit_target_diameter_km = photocentre_diameter_km;
    AstDynEngine engine;
    engine.set_config(config);
    engine.set_initial_orbit(teucer_jpl_orbit());
    for (auto observation : observations::read_gaia_sso_csv(
             std::string(ASTDYN_TEST_DATA_DIR) + "/2797_gaia_fpr.csv")) {
        observation.observatory_code = station;
        engine.add_observation(observation);
    }
    return engine.orbit_residuals();
}

double chi_squared(
    const std::vector<orbit_determination::ObservationResidual>& residuals) {
    double sum = 0.0;
    for (const auto& residual : residuals) sum += residual.chi_squared;
    return sum;
}

bool has_ephemeris() {
    return ephemeris_path() && std::ifstream(ephemeris_path()).good();
}

}  // namespace

TEST(GaiaLightDeflection, FiniteDistanceBendingIsErfa) {
    const Eigen::Vector3d to_sun(AU_M, 0.0, 0.0);
    for (const auto& c : {ErfaCase{60.0, 4.6, 5.612038},
                          ErfaCase{120.0, 4.6, 1.914480},
                          ErfaCase{90.0, 2.0, 2.516589}}) {
        const double psi = c.elongation_deg * DEG;
        const Eigen::Vector3d direction(std::cos(psi), std::sin(psi), 0.0);
        const Eigen::Vector3d bent = astrometry::deflected_finite_source(
            direction * c.distance_au * AU_M, to_sun);
        EXPECT_NEAR(direction.cross(bent).norm() * MAS_PER_RAD, c.shift_mas,
                    1e-4);
        EXPECT_LT(bent.x(), direction.x()) << "away from the Sun";
    }
}

TEST(GaiaLightDeflection, OtherStationsAreLeftAsTheyAre) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto off = teucer_residuals(false, "250");
    const auto on = teucer_residuals(true, "250");
    ASSERT_EQ(off.size(), on.size());
    for (std::size_t i = 0; i < off.size(); ++i)
        EXPECT_EQ(off[i].residual_ra.to_rad(), on[i].residual_ra.to_rad());
}

TEST(GaiaLightDeflection, TeucerFprPositionsAgreeWithJplOnlyWhenBent) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto off = teucer_residuals(false, "258");
    const auto on = teucer_residuals(true, "258");
    ASSERT_EQ(on.size(), 65u);
    RecordProperty("chi2_off", std::to_string(chi_squared(off)));
    RecordProperty("chi2_on", std::to_string(chi_squared(on)));
    EXPECT_LT(chi_squared(on), 0.5 * chi_squared(off));
}

// Deflection moves the computed place away from the Sun, the photocentre
// towards it: opposite signs on every transit, and up to 2/3 of the radius
// (17 mas at 4 au) times sin(phase / 2) <= 0.1.
TEST(GaiaPhotocentre, MovesTheGaiaPlacesAgainstTheDeflection) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto plain = teucer_residuals(false, "258");
    const auto bent = teucer_residuals(true, "258");
    const auto lit = teucer_residuals(false, "258", 100.0);
    ASSERT_EQ(lit.size(), plain.size());
    for (std::size_t i = 0; i < plain.size(); ++i) {
        const double bent_rad =
            bent[i].residual_ra.to_rad() - plain[i].residual_ra.to_rad();
        const double lit_rad =
            lit[i].residual_ra.to_rad() - plain[i].residual_ra.to_rad();
        EXPECT_LT(bent_rad * lit_rad, 0.0);
        EXPECT_LT(std::abs(lit_rad) * MAS_PER_RAD, 1.7);
    }
}

TEST(GaiaPhotocentre, OtherStationsAreLeftAsTheyAre) {
    if (!has_ephemeris()) GTEST_SKIP() << "ASTDYN_EPHEMERIS_PATH not set";
    const auto plain = teucer_residuals(false, "250");
    const auto lit = teucer_residuals(false, "250", 100.0);
    for (std::size_t i = 0; i < plain.size(); ++i)
        EXPECT_EQ(plain[i].residual_ra.to_rad(), lit[i].residual_ra.to_rad());
}

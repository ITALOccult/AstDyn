/**
 * @file test_deprecated_api.cpp
 * @brief The signatures declared deprecated, to be removed by 2027-03-01,
 *        still do what their replacements do.
 */
#include <gtest/gtest.h>

#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/StellarCovariance.hpp"
#include "astdyn/catalog/UCAC4Catalog.hpp"
#include "astdyn/catalog/gaia/types.h"
#include "astdyn/ephemeris/AsteroidPerturbations.hpp"
#include "astdyn/ephemeris/PositionCalculator.hpp"
#include "astdyn/io/AstDysOrbitFitter.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/math/MathUtils.hpp"
#include "astdyn/orbfit/integrator.h"
#include "astdyn/orbfit/planet_cache.h"
#include "astdyn/orbit_determination/BlockNormalEquations.hpp"
#include "astdyn/orbit_determination/LeastSquaresFitter.hpp"
#include "astdyn/orbit_determination/OrbitFitter.hpp"
#include "astdyn/orbit_determination/Residuals.hpp"
#include "astdyn/orbit_determination/StateTransitionMatrix.hpp"
#include "astdyn/propagation/AASIntegrator.hpp"

#pragma GCC diagnostic ignored "-Wdeprecated-declarations"

namespace {

using namespace astdyn;
using core::Switch;
namespace od = astdyn::orbit_determination;

struct OpenAas : propagation::AASIntegrator {
    bool is_symmetric() const { return settings_.is_time_symmetric; }
};

struct OpenLeastSquares : od::LeastSquaresOptions {
    bool rejects() const { return outlier_rejection_; }
};

struct OpenStm : od::StmConfiguration<core::GCRF> {
    using StmConfiguration::StmConfiguration;
    bool is_numerical() const { return use_numerical_jacobian_; }
};

struct OpenCorrections : od::ResidualCorrections<core::GCRF> {
    bool light_time() const { return light_time_correction_; }
    bool aberration() const { return aberration_correction_; }
    bool deflection() const { return light_deflection_; }
    bool gaia_deflection() const { return gaia_light_deflection_; }
};

struct MissingCatalog : std::runtime_error {
    MissingCatalog() : std::runtime_error("no catalog") {}
};

ephemeris::KeplerianElements ceres_like() {
    ephemeris::KeplerianElements elements;
    elements.a = 2.77;
    elements.e = 0.08;
    elements.i = 0.18;
    elements.Omega = 1.4;
    elements.omega = 1.3;
    elements.M = 2.1;
    elements.epoch = time::EpochTDB::from_mjd(61000.0);
    return elements;
}

}  // namespace

TEST(DeprecatedApi, VerboseOfEngineAndFitter) {
    AstDynEngine engine;
    for (const bool is_verbose : {true, false}) {
        engine.set_verbose(is_verbose);
        EXPECT_EQ(engine.config().verbose, is_verbose);
        engine.set_verbose(Switch{!is_verbose});
        EXPECT_EQ(engine.config().verbose, !is_verbose);
    }
    io::AstDysOrbitFitter fitter;
    fitter.set_verbose(false);
    fitter.set_verbose(Switch::Off);
}

TEST(DeprecatedApi, SwitchesOfIntegratorAndFit) {
    OpenAas aas;
    OpenLeastSquares least_squares;
    OpenStm stm{nullptr};
    for (const bool is_on : {true, false}) {
        aas.set_time_symmetric_step(is_on);
        EXPECT_EQ(aas.is_symmetric(), is_on);
        aas.set_time_symmetric_step(Switch{!is_on});
        EXPECT_EQ(aas.is_symmetric(), !is_on);
        least_squares.set_outlier_rejection(is_on);
        EXPECT_EQ(least_squares.rejects(), is_on);
        least_squares.set_outlier_rejection(Switch{!is_on});
        EXPECT_EQ(least_squares.rejects(), !is_on);
        stm.set_use_numerical_jacobian(is_on);
        EXPECT_EQ(stm.is_numerical(), is_on);
        stm.set_use_numerical_jacobian(Switch{!is_on});
        EXPECT_EQ(stm.is_numerical(), !is_on);
    }
}

TEST(DeprecatedApi, CorrectionsOfTheResiduals) {
    OpenCorrections corrections;
    for (const bool is_on : {true, false}) {
        corrections.set_light_time_correction(is_on);
        EXPECT_EQ(corrections.light_time(), is_on);
        corrections.set_light_time_correction(Switch{!is_on});
        EXPECT_EQ(corrections.light_time(), !is_on);
        corrections.set_aberration_correction(is_on);
        EXPECT_EQ(corrections.aberration(), is_on);
        corrections.set_aberration_correction(Switch{!is_on});
        EXPECT_EQ(corrections.aberration(), !is_on);
        corrections.set_light_deflection(is_on);
        EXPECT_EQ(corrections.deflection(), is_on);
        corrections.set_light_deflection(Switch{!is_on});
        EXPECT_EQ(corrections.deflection(), !is_on);
        corrections.set_gaia_light_deflection(is_on);
        EXPECT_EQ(corrections.gaia_deflection(), is_on);
        corrections.set_gaia_light_deflection(Switch{!is_on});
        EXPECT_EQ(corrections.gaia_deflection(), !is_on);
    }
}

TEST(DeprecatedApi, CorrectionsOfTheFitter) {
    AstDynEngine engine;
    od::OrbitFitter<core::GCRF> fitter(engine.getEphemeris(),
                                       engine.propagator());
    EXPECT_NO_THROW(fitter.set_corrections(true, false));
    EXPECT_NO_THROW(fitter.set_corrections(Switch::On, Switch::Off));
    EXPECT_NO_THROW(fitter.set_gaia_light_deflection(true));
    EXPECT_NO_THROW(fitter.set_gaia_light_deflection(Switch::On));
}

TEST(DeprecatedApi, FrameOfTheTwoBodyPositions) {
    using ephemeris::OutputFrame;
    using Calculator = ephemeris::PositionCalculator;
    const auto epoch = time::EpochTDB::from_mjd(61100.0);
    const auto position = [&](auto frame) {
        return Calculator::computePosition(ceres_like(), epoch, frame)
            .to_eigen_si()
            .eval();
    };
    EXPECT_EQ(position(true), position(OutputFrame::EQUATORIAL));
    EXPECT_EQ(position(false), position(OutputFrame::ECLIPTIC));
    EXPECT_NE(position(true), position(false));
    EXPECT_EQ(position(true),
              Calculator::computePosition(ceres_like(), epoch).to_eigen_si());

    Eigen::VectorXd state(3);
    state << 1.1, -0.7, 0.3;
    const auto of_state = [&](auto frame) {
        return Calculator::computePositionFromState(state, frame)
            .to_eigen_si()
            .eval();
    };
    EXPECT_EQ(of_state(true), of_state(OutputFrame::EQUATORIAL));
    EXPECT_EQ(of_state(false), of_state(OutputFrame::ECLIPTIC));
    EXPECT_NE(of_state(true), of_state(false));
}

TEST(DeprecatedApi, FrameOfTheAsteroidPerturbations) {
    using ephemeris::PerturbationFrame;
    ephemeris::AsteroidPerturbations asteroids;
    asteroids.loadAstDynDefaultSet();
    const Eigen::Vector3d at(2.0, 0.4, 0.1);
    const Eigen::Vector3d sun = Eigen::Vector3d::Zero();
    const double mjd = 61000.0;
    EXPECT_EQ(asteroids.computePerturbationRaw(at, mjd, sun, true),
              asteroids.computePerturbationRaw(at, mjd, sun,
                                               PerturbationFrame::ECLIPTIC));
    EXPECT_EQ(asteroids.computePerturbationRaw(at, mjd, sun, false),
              asteroids.computePerturbationRaw(at, mjd, sun,
                                               PerturbationFrame::EQUATORIAL));
    EXPECT_NE(asteroids.computePerturbationRaw(at, mjd, sun, true),
              asteroids.computePerturbationRaw(at, mjd, sun, false));
    EXPECT_EQ(
        asteroids.perturbationGradientRaw(at, mjd, true),
        asteroids.perturbationGradientRaw(at, mjd, PerturbationFrame::ECLIPTIC));
    EXPECT_EQ(asteroids.perturbationGradientRaw(at, mjd, false),
              asteroids.perturbationGradientRaw(at, mjd,
                                                PerturbationFrame::EQUATORIAL));
    asteroids.setAsteroidEnabled(4, false);
    EXPECT_FALSE(asteroids.isAsteroidEnabled(4));
    asteroids.setAsteroidEnabled(4, Switch::On);
    EXPECT_TRUE(asteroids.isAsteroidEnabled(4));
}

TEST(DeprecatedApi, UnitOfTheStellarCovariance) {
    using astrometry::CovarianceUnit;
    const Eigen::Matrix<double, 5, 5> c5 =
        Eigen::Matrix<double, 5, 5>::Identity() * 0.02;
    const astrometry::ParallaxFactors factors{0.3, -0.6};
    const auto covariance = [&](auto unit) {
        return astrometry::stellar_covariance(c5, 10.4, factors, unit).eval();
    };
    EXPECT_EQ(covariance(true), covariance(CovarianceUnit::RAD2));
    EXPECT_EQ(covariance(false), covariance(CovarianceUnit::MAS2));
    EXPECT_NE(covariance(true), covariance(false));
    EXPECT_EQ(covariance(true),
              astrometry::stellar_covariance(c5, 10.4, factors));
}

TEST(DeprecatedApi, KindOfTheStandardDeviation) {
    Eigen::VectorXd values(4);
    values << 1.0, 2.0, 4.0, 8.0;
    EXPECT_EQ(math::standard_deviation(values, true),
              math::standard_deviation(values, math::Deviation::SAMPLE));
    EXPECT_EQ(math::standard_deviation(values, false),
              math::standard_deviation(values, math::Deviation::POPULATION));
    EXPECT_EQ(math::standard_deviation(values, true),
              math::standard_deviation(values));
}

TEST(DeprecatedApi, OfflineMode) {
    const bool was_offline = io::is_offline_mode();
    io::set_offline_mode(true);
    EXPECT_TRUE(io::is_offline_mode());
    io::set_offline_mode(Switch::Off);
    EXPECT_FALSE(io::is_offline_mode());
    io::set_offline_mode(was_offline);
}

TEST(DeprecatedApi, CatalogGuards) {
    EXPECT_THROW(catalog::require_initialized<MissingCatalog>(false),
                 MissingCatalog);
    EXPECT_NO_THROW(catalog::require_initialized<MissingCatalog>(true));
    EXPECT_THROW(catalog::no_stars<MissingCatalog>(false), MissingCatalog);
    EXPECT_TRUE(catalog::no_stars<MissingCatalog>(true).empty());

    EXPECT_THROW(catalog::UCAC4Catalog::instance(),
                 catalog::UCAC4NotInitialized);
    catalog::UCAC4Catalog::initialize("/no/such/folder");
    EXPECT_EQ(catalog::UCAC4Catalog::instance().data_dir(), "/no/such/folder");
    EXPECT_FALSE(catalog::UCAC4Catalog::instance().by_name("x").has_value());
    catalog::UCAC4Catalog::shutdown();
    EXPECT_THROW(catalog::UCAC4Catalog::instance(),
                 catalog::UCAC4NotInitialized);
}

TEST(DeprecatedApi, OrbfitHeaders) {
    EXPECT_EQ(orbfit::full_turn_angle(0.3, true),
              orbfit::full_turn_angle(0.3, orbfit::HalfTurn::SECOND));
    EXPECT_EQ(orbfit::full_turn_angle(0.3, false),
              orbfit::full_turn_angle(0.3, orbfit::HalfTurn::FIRST));
    const orbfit::State6 state{1.2, 0.3, 0.1, -0.004, 0.015, 0.001};
    EXPECT_EQ(orbfit::eom_fast(state, 61000.0, true),
              orbfit::eom_fast(state, 61000.0,
                               orbfit::PlanetPerturbations::ALL));
    EXPECT_EQ(orbfit::eom_fast(state, 61000.0, false),
              orbfit::eom_fast(state, 61000.0,
                               orbfit::PlanetPerturbations::NONE));
}

TEST(DeprecatedApi, RejectionOfTheGaiaObservations) {
    namespace dc = od::differential_correction;
    std::vector<od::ObservationResidual> residuals(2);
    residuals[0].observatory_code = observations::GAIA_FPR_STATION;
    residuals[0].chi_squared = residuals[1].chi_squared = 1.0e6;
    dc::flag_carpino_outliers(residuals, {}, true);
    EXPECT_FALSE(residuals[0].outlier);
    EXPECT_TRUE(residuals[1].outlier);
    dc::flag_carpino_outliers(residuals, {}, false);
    EXPECT_TRUE(residuals[0].outlier);
    dc::flag_carpino_outliers(residuals, {}, dc::GaiaFprRejection::EXEMPT);
    EXPECT_FALSE(residuals[0].outlier);
}

TEST(DeprecatedApi, ChecksOfTheGaiaQueries) {
    using namespace ioc::gaia;
    EXPECT_TRUE(isValidCoordinate({10.0, 20.0}));
    EXPECT_FALSE(isValidCoordinate({10.0, 95.0}));
    EXPECT_FALSE(checked(EquatorialCoordinates{10.0, 95.0}).has_value());

    QueryParams cone;
    EXPECT_TRUE(isValidQueryParams(cone));
    cone.radius = 0.0;
    EXPECT_FALSE(isValidQueryParams(cone));
    EXPECT_FALSE(checked(cone).has_value());

    EXPECT_TRUE(isValidBoxRegion({10.0, 20.0, -5.0, 5.0}));
    EXPECT_FALSE(isValidBoxRegion({20.0, 10.0, -5.0, 5.0}));
    EXPECT_FALSE(checked(BoxRegion{20.0, 10.0, -5.0, 5.0}).has_value());

    CorridorQueryParams corridor;
    EXPECT_FALSE(corridor.isValid());
    corridor.path.resize(2);
    EXPECT_TRUE(corridor.isValid());
    EXPECT_TRUE(checked(corridor).has_value());

    OrbitQueryParams orbit;
    EXPECT_FALSE(orbit.isValid());
    orbit.t_end = 1.0;
    orbit.polynomials.resize(1);
    EXPECT_TRUE(orbit.isValid());
    EXPECT_TRUE(checked(orbit).has_value());

    GaiaStar star;
    EXPECT_FALSE(star.isValid());
    star.source_id = 1;
    star.phot_g_mean_mag = 12.0;
    EXPECT_TRUE(star.isValid());
    EXPECT_TRUE(checked(star).has_value());
}

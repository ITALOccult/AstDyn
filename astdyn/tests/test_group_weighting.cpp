/**
 * @file test_group_weighting.cpp
 * @brief Group weighting of the second pass: factor K, shared error of a
 *        block (Sherman-Morrison), bias of a TESS sector.
 */

#include <gtest/gtest.h>

#include <astdyn/core/Constants.hpp>
#include <astdyn/orbit_determination/BlockNormalEquations.hpp>
#include <astdyn/orbit_determination/GroupWeighting.hpp>
#include <cmath>
#include <random>

using namespace astdyn;
using namespace astdyn::orbit_determination;
using observations::OpticalObservation;

namespace {

constexpr double SIGMA_ARCSEC = 0.5;

OpticalObservation observation_at(const std::string& station, double mjd_utc) {
    OpticalObservation obs;
    obs.observatory_code = station;
    obs.time = time::EpochUTC::from_mjd(mjd_utc);
    obs.sigma_ra = astrometry::Angle::from_arcsec(SIGMA_ARCSEC);
    obs.sigma_dec = astrometry::Angle::from_arcsec(SIGMA_ARCSEC);
    return obs;
}

ObservationResidual residual_of(const OpticalObservation& obs, double ra_arcsec,
                                double dec_arcsec) {
    ObservationResidual r{};
    r.time = obs.time;
    r.observatory_code = obs.observatory_code;
    r.residual_ra = astrometry::Angle::from_arcsec(ra_arcsec);
    r.residual_dec = astrometry::Angle::from_arcsec(dec_arcsec);
    r.computed_dec = astrometry::Declination::from_rad(0.0);
    r.outlier = false;
    return r;
}

double rad2(double arcsec) {
    const double rad = arcsec * constants::ARCSEC_TO_RAD;
    return rad * rad;
}

/// Observations and residuals of one test, kept together.
struct Sample {
    std::vector<OpticalObservation> observations;
    std::vector<ObservationResidual> residuals;

    void add(const OpticalObservation& obs, double ra_arcsec,
             double dec_arcsec) {
        observations.push_back(obs);
        residuals.push_back(residual_of(obs, ra_arcsec, dec_arcsec));
    }
};

/// Dense A^T C^-1 A for the 5 observations of one block, as the reference.
Eigen::MatrixXd dense_normal_matrix(
    const differential_correction::DesignMatrix& dm, double shared_rad2) {
    const int rows = dm.A.rows();
    Eigen::MatrixXd covariance = Eigen::MatrixXd::Zero(rows, rows);
    for (int i = 0; i < rows; ++i)
        for (int j = i % 2; j < rows; j += 2)
            covariance(i, j) =
                shared_rad2 + (i == j ? 1.0 / dm.weights(i) : 0.0);
    return dm.A.transpose() * covariance.inverse() * dm.A;
}

}  // namespace

// 40 observations at 1" with sigma 0.5": chi 4 per equation, so
// K^2 = 320 / (80 (1 - 6/80)) = 4.324.
TEST(GroupWeighting, FactorIsTheScatterOverTheSigma) {
    Sample sample;
    for (int i = 0; i < 40; ++i)
        sample.add(observation_at("Z98", 60000.0 + i), i % 2 ? 1.0 : -1.0,
                   i % 2 ? -1.0 : 1.0);
    const auto plan = plan_group_weighting(
        GroupWeightingMode::K, {sample.observations, sample.residuals});
    EXPECT_NEAR(plan.sigma_factors.front(), std::sqrt(320.0 / 74.0), 1e-12);
    EXPECT_EQ(plan.blocks.front(), -1);
}

// Ten nights of four observations, all at the night's offset of +-0.6":
// the error is all shared, b = 0.6", and nothing is left for K.
TEST(GroupWeighting, SharedErrorIsTheMeanProductInsideANight) {
    Sample sample;
    for (int night = 0; night < 10; ++night)
        for (int k = 0; k < 4; ++k)
            sample.add(observation_at("Z98", 60000.0 + night + 0.01 * k),
                       night % 2 ? 0.6 : -0.6, night % 2 ? -0.6 : 0.6);
    const auto plan = plan_group_weighting(
        GroupWeightingMode::K_BLOCK, {sample.observations, sample.residuals});
    ASSERT_EQ(plan.block_variances.size(), 10u);
    EXPECT_NEAR(plan.block_variances.front().ra_rad2, rad2(0.6), 1e-24);
    EXPECT_NEAR(plan.block_variances.front().dec_rad2, rad2(0.6), 1e-24);
    EXPECT_DOUBLE_EQ(plan.sigma_factors.front(), 1.0);
}

TEST(GroupWeighting, ShermanMorrisonMatchesTheDenseInverse) {
    differential_correction::DesignMatrix dm;
    dm.valid_indices.assign(5, 0);
    differential_correction::resize_design(dm);
    std::mt19937 random(7);
    std::normal_distribution<double> unit;
    for (int i = 0; i < dm.A.rows(); ++i) {
        for (int j = 0; j < dm.A.cols(); ++j) dm.A(i, j) = unit(random);
        dm.b(i) = unit(random);
        dm.weights(i) = 1.0 / rad2(SIGMA_ARCSEC * (1.0 + 0.1 * i));
    }
    dm.blocks.assign(5, 0);
    const double shared = rad2(0.3);
    const auto normal =
        differential_correction::normal_system(dm, {{shared, shared}});
    const Eigen::MatrixXd dense = dense_normal_matrix(dm, shared);
    EXPECT_LT((normal.matrix - dense).norm() / dense.norm(), 1e-10);
}

// y = A x + bias on the sector's rows: the system gives back both.
TEST(GroupWeighting, SectorBiasIsFittedWithTheElements) {
    differential_correction::DesignMatrix dm;
    dm.valid_indices.assign(40, 0);
    DifferentialCorrectorSettings settings;
    settings.bias_groups = 1;
    differential_correction::resize_design(
        dm, differential_correction::parameter_count(settings));
    std::mt19937 random(11);
    std::normal_distribution<double> unit;
    const Eigen::Vector<double, 6> elements =
        Eigen::Vector<double, 6>::Random();
    const Eigen::Vector2d bias(1.2e-6, -2e-6);
    for (int i = 0; i < 40; ++i) {
        OpticalObservation obs = observation_at("C57", 60000.0 + 0.1 * i);
        obs.bias_group = i % 2 ? 0 : -1;
        for (int j = 0; j < 2 * 6; ++j)
            dm.A(2 * i + j / 6, j % 6) = unit(random);
        differential_correction::place_bias_columns(dm, i, obs);
        dm.weights.segment<2>(2 * i).setOnes();
    }
    Eigen::VectorXd truth(8);
    truth << elements, bias;
    dm.b = dm.A * truth;
    const auto normal = differential_correction::normal_system(dm, {});
    const Eigen::VectorXd fitted = normal.matrix.ldlt().solve(normal.rhs);
    EXPECT_LT((fitted - truth).norm(), 1e-9);
}

// A TESS sector whose residuals sit at +0.3" is biased; it gets bias
// parameters instead of a shared error.
TEST(GroupWeighting, SignificantSectorMeanIsABias) {
    Sample sample;
    for (int i = 0; i < 40; ++i)
        sample.add(observation_at("C57", 60000.0 + 0.2 * i),
                   0.3 + (i % 2 ? 0.2 : -0.2), i % 2 ? 0.2 : -0.2);
    const auto plan = plan_group_weighting(
        GroupWeightingMode::K_BLOCK_BIAS,
        {sample.observations, sample.residuals});
    ASSERT_EQ(plan.bias_group_count, 1);
    EXPECT_EQ(plan.biased_sectors.front(), "C57#S0");
    EXPECT_EQ(plan.bias_groups.front(), 0);
    EXPECT_EQ(plan.blocks.front(), -1);
}

TEST(GroupWeighting, CarpinoRejectsOverEightAndTakesBackUnderSeven) {
    std::vector<ObservationResidual> previous(3), current(3);
    previous[1].outlier = true;
    previous[2].outlier = true;
    current[0].chi_squared = 7.5;
    current[1].chi_squared = 7.5;
    current[2].chi_squared = 6.5;
    differential_correction::flag_carpino_outliers(
        current, previous, differential_correction::GaiaFprRejection::ALLOWED);
    EXPECT_FALSE(current[0].outlier);
    EXPECT_TRUE(current[1].outlier);
    EXPECT_FALSE(current[2].outlier);
}

// Data as strong as the prior on a bias: the fitted bias is half way to
// the data's value; the elements are untouched.
TEST(GroupWeighting, PriorPullsTheSectorBiasTowardsZero) {
    const double sigma_rad = group_weighting::BIAS_PRIOR_SIGMA_ARCSEC *
                             constants::ARCSEC_TO_RAD;
    const double weight = 1.0 / (sigma_rad * sigma_rad);
    differential_correction::NormalSystem normal{
        weight * Eigen::MatrixXd::Identity(8, 8),
        weight * Eigen::VectorXd::Constant(8, 1e-6)};
    differential_correction::add_bias_prior(normal, Eigen::VectorXd::Zero(2));
    const Eigen::VectorXd fitted = normal.matrix.ldlt().solve(normal.rhs);
    EXPECT_NEAR(fitted(0), 1e-6, 1e-18);
    EXPECT_NEAR(fitted(6), 0.5e-6, 1e-18);
    EXPECT_NEAR(fitted(7), 0.5e-6, 1e-18);
}

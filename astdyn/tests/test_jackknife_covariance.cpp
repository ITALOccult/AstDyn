/**
 * @file test_jackknife_covariance.cpp
 * @brief Jackknife covariance over groups of observations.
 */

#include <gtest/gtest.h>

#include <astdyn/orbit_determination/GroupWeighting.hpp>
#include <astdyn/orbit_determination/JackknifeCovariance.hpp>
#include <random>

using namespace astdyn;
using namespace astdyn::orbit_determination;
using differential_correction::DesignMatrix;
using differential_correction::NormalSystem;
using observations::OpticalObservation;

namespace {

constexpr int OBSERVATIONS = 60;
constexpr int GROUPS = 12;

/// A linear problem: random design, residuals with an error per group.
DesignMatrix synthetic_design(int groups) {
    std::mt19937 random(7);
    std::normal_distribution<double> normal(0.0, 1.0);
    DesignMatrix dm;
    dm.A = Eigen::MatrixXd::NullaryExpr(
        2 * OBSERVATIONS, STATE_SIZE, [&] { return normal(random); });
    dm.b = Eigen::VectorXd::NullaryExpr(2 * OBSERVATIONS,
                                        [&] { return normal(random); });
    dm.weights = Eigen::VectorXd::Constant(2 * OBSERVATIONS, 4.0);
    for (int i = 0; i < OBSERVATIONS; ++i) dm.groups.push_back(i % groups);
    return dm;
}

NormalSystem plain_normal(const DesignMatrix& dm) {
    return differential_correction::normal_system(dm, {});
}

/// Least squares on the rows outside @p group, solved again from scratch.
Eigen::VectorXd refit_without(const DesignMatrix& dm, int group) {
    std::vector<int> rows;
    for (int i = 0; i < OBSERVATIONS; ++i)
        if (dm.groups[i] != group) rows.insert(rows.end(), {2 * i, 2 * i + 1});
    Eigen::MatrixXd a(rows.size(), STATE_SIZE);
    Eigen::VectorXd b(rows.size());
    for (size_t k = 0; k < rows.size(); ++k) {
        a.row(k) = dm.A.row(rows[k]) * std::sqrt(dm.weights(rows[k]));
        b(k) = dm.b(rows[k]) * std::sqrt(dm.weights(rows[k]));
    }
    return a.colPivHouseholderQr().solve(b);
}

OpticalObservation observation_at(const std::string& station, double mjd) {
    OpticalObservation obs;
    obs.observatory_code = station;
    obs.time = time::EpochUTC::from_mjd(mjd);
    return obs;
}

}  // namespace

TEST(JackknifeCovariance, MatchesTheSpreadOfTrueRefits) {
    const DesignMatrix dm = synthetic_design(GROUPS);
    const Eigen::VectorXd all = refit_without(dm, -1);
    std::vector<Eigen::VectorXd> shifts;
    for (int g = 0; g < GROUPS; ++g) shifts.push_back(refit_without(dm, g) - all);
    const Eigen::MatrixXd expected =
        differential_correction::jackknife_spread(shifts);
    const Eigen::MatrixXd jackknife =
        differential_correction::jackknife_covariance(dm, plain_normal);
    EXPECT_LT((jackknife - expected).norm(), 1e-10 * expected.norm());
}

TEST(JackknifeCovariance, FewGroupsKeepTheFormalCovariance) {
    const DesignMatrix dm = synthetic_design(GROUPS / 2);
    const Eigen::MatrixXd formal = plain_normal(dm).matrix.inverse();
    const Eigen::MatrixXd jackknife =
        differential_correction::jackknife_covariance(dm, plain_normal);
    EXPECT_LT((jackknife - formal).norm(), 1e-12 * formal.norm());
}

TEST(JackknifeCovariance, SmallYearsJoinTheirStationAndTessGoesBySector) {
    std::vector<OpticalObservation> obs;
    for (int i = 0; i < 40; ++i) obs.push_back(observation_at("F51", 60000 + i));
    for (int i = 0; i < 5; ++i) obs.push_back(observation_at("F51", 60400 + i));
    for (int i = 0; i < 5; ++i) obs.push_back(observation_at("F51", 60800 + i));
    for (int i = 0; i < 4; ++i) obs.push_back(observation_at("C57", 59000 + i));
    for (int i = 0; i < 4; ++i) obs.push_back(observation_at("C57", 59030 + i));
    EXPECT_EQ(assign_jackknife_groups(obs), 4);
    EXPECT_NE(obs[0].jackknife_group, obs[40].jackknife_group);
    EXPECT_EQ(obs[40].jackknife_group, obs[45].jackknife_group);
    EXPECT_NE(obs[50].jackknife_group, obs[54].jackknife_group);
}

TEST(JackknifeCovariance, CovarianceIsNamedInTheConfiguration) {
    EXPECT_FALSE(is_jackknife_covariance_named("formal"));
    EXPECT_TRUE(is_jackknife_covariance_named("jackknife"));
    EXPECT_THROW(is_jackknife_covariance_named("bootstrap"),
                 std::invalid_argument);
}

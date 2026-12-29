/**
 * @file test_jackknife_covariance.cpp
 * @brief Jackknife covariance over groups of observations.
 */

#include <gtest/gtest.h>

#include <astdyn/orbit_determination/ClusterCovariance.hpp>
#include <astdyn/orbit_determination/FormalFloor.hpp>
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
    EXPECT_TRUE(is_cluster_covariance_named("cr2"));
    EXPECT_FALSE(is_cluster_covariance_named("jackknife"));
    EXPECT_THROW(is_jackknife_covariance_named("bootstrap"),
                 std::invalid_argument);
}

namespace {

/// CR2 from its textbook formula, with the full residual maker of each group:
/// N^-1 sum_g A_g^T W_g^(1/2) (I - P_gg)^(-1/2) e_g e_g^T (...)^T N^-1.
Eigen::MatrixXd textbook_cr2(const DesignMatrix& dm, int groups) {
    const Eigen::VectorXd root = dm.weights.cwiseSqrt();
    const Eigen::MatrixXd x = root.asDiagonal() * dm.A;
    const Eigen::VectorXd y = root.asDiagonal() * dm.b;
    const Eigen::MatrixXd inverse = (x.transpose() * x).inverse();
    const Eigen::VectorXd residual = y - x * (inverse * (x.transpose() * y));
    Eigen::MatrixXd meat = Eigen::MatrixXd::Zero(STATE_SIZE, STATE_SIZE);
    for (int g = 0; g < groups; ++g) {
        std::vector<int> rows;
        for (int i = 0; i < OBSERVATIONS; ++i)
            if (dm.groups[i] == g) rows.insert(rows.end(), {2 * i, 2 * i + 1});
        const Eigen::MatrixXd xg = x(rows, Eigen::all);
        const Eigen::MatrixXd maker =
            Eigen::MatrixXd::Identity(rows.size(), rows.size()) -
            xg * inverse * xg.transpose();
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> modes(maker);
        const Eigen::VectorXd score = xg.transpose() *
            (modes.operatorInverseSqrt() * residual(rows));
        meat += score * score.transpose();
    }
    return inverse * meat * inverse;
}

double smallest_ratio(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b) {
    return Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd>(a, b)
        .eigenvalues().minCoeff();
}

/// Errors far larger than the weights say: the floor is not reached.
DesignMatrix noisy_design(double error_factor) {
    DesignMatrix dm = synthetic_design(GROUPS);
    dm.b *= error_factor;
    return dm;
}

}  // namespace

TEST(ClusterCovariance, MatchesTheTextbookFormulaAboveTheFloor) {
    const DesignMatrix dm = noisy_design(20.0);
    const Eigen::MatrixXd expected = textbook_cr2(dm, GROUPS);
    ASSERT_GT(smallest_ratio(expected, plain_normal(dm).matrix.inverse()), 1.0);
    const Eigen::MatrixXd covariance =
        differential_correction::cluster_covariance(dm, plain_normal);
    EXPECT_LT((covariance - expected).norm(), 1e-9 * expected.norm());
}

TEST(ClusterCovariance, NeverBelowTheFormalCovariance) {
    const DesignMatrix dm = noisy_design(1e-3);
    const Eigen::MatrixXd formal = plain_normal(dm).matrix.inverse();
    EXPECT_LT(smallest_ratio(differential_correction::jackknife_covariance(
                                 dm, plain_normal), formal), 1e-3);
    const Eigen::MatrixXd covariance =
        differential_correction::cluster_covariance(dm, plain_normal);
    EXPECT_LT((covariance - formal).norm(), 1e-9 * formal.norm());
}

// One group with all but a trace of the weight on a direction: the jackknife
// grows without bound, CR2 does not.
TEST(ClusterCovariance, ADominantGroupDoesNotBlowItUp) {
    DesignMatrix dm = synthetic_design(GROUPS);
    for (int i = 0; i < OBSERVATIONS; ++i)
        if (dm.groups[i] != 0) dm.A.block<2, 1>(2 * i, 0) *= 1e-3;
    const auto sigma = [](const Eigen::MatrixXd& c) { return std::sqrt(c(0, 0)); };
    const double formal = sigma(plain_normal(dm).matrix.inverse());
    EXPECT_GT(sigma(differential_correction::jackknife_covariance(dm, plain_normal)), 30.0 * formal);
    EXPECT_LT(sigma(differential_correction::cluster_covariance(dm, plain_normal)), 10.0 * formal);
}

TEST(ClusterCovariance, FewGroupsKeepTheFormalCovariance) {
    const DesignMatrix dm = synthetic_design(GROUPS / 2);
    const Eigen::MatrixXd formal = plain_normal(dm).matrix.inverse();
    EXPECT_LT((differential_correction::cluster_covariance(dm, plain_normal) - formal).norm(),
              1e-12 * formal.norm());
}

TEST(FlooredJackknife, IsTheJackknifeWhereTheSpreadIsLarger) {
    const DesignMatrix dm = noisy_design(20.0);
    const Eigen::MatrixXd jackknife =
        differential_correction::jackknife_covariance(dm, plain_normal);
    ASSERT_GT(smallest_ratio(jackknife, plain_normal(dm).matrix.inverse()), 1.0);
    const Eigen::MatrixXd floored =
        differential_correction::floored_jackknife_covariance(dm, plain_normal);
    EXPECT_LT((floored - jackknife).norm(), 1e-9 * jackknife.norm());
}

// Some directions above the formal covariance and some below: never under
// either of the two.
TEST(FlooredJackknife, IsNeverBelowTheFormalNorTheJackknife) {
    const DesignMatrix dm = noisy_design(1.5);
    const Eigen::MatrixXd formal = plain_normal(dm).matrix.inverse();
    const Eigen::MatrixXd jackknife =
        differential_correction::jackknife_covariance(dm, plain_normal);
    ASSERT_LT(smallest_ratio(jackknife, formal), 1.0);
    ASSERT_LT(smallest_ratio(formal, jackknife), 1.0);
    const Eigen::MatrixXd floored =
        differential_correction::floored_jackknife_covariance(dm, plain_normal);
    EXPECT_GT(smallest_ratio(floored, formal), 1.0 - 1e-9);
    EXPECT_GT(smallest_ratio(floored, jackknife), 1.0 - 1e-9);
}

TEST(FlooredJackknife, FewGroupsKeepTheFormalCovariance) {
    const DesignMatrix dm = synthetic_design(GROUPS / 2);
    EXPECT_EQ(differential_correction::floored_jackknife_covariance(dm, plain_normal),
              Eigen::MatrixXd(plain_normal(dm).matrix.inverse()));
}

// The state in au and au/day with A2 of 1e-14: the scales do not matter.
TEST(FlooredJackknife, HoldsWithParametersOfVeryDifferentScale) {
    DesignMatrix dm = noisy_design(1.5);
    const Eigen::MatrixXd plain =
        differential_correction::floored_jackknife_covariance(dm, plain_normal);
    Eigen::VectorXd scale = Eigen::VectorXd::Ones(STATE_SIZE);
    scale(0) = 1e8;
    scale(5) = 1e-6;
    dm.A = dm.A * scale.asDiagonal();
    const Eigen::MatrixXd scaled =
        differential_correction::floored_jackknife_covariance(dm, plain_normal);
    const Eigen::MatrixXd back = scale.asDiagonal() * scaled * scale.asDiagonal();
    EXPECT_LT((back - plain).norm(), 1e-8 * plain.norm());
}

TEST(FormalFloor, WithoutAnInverseTheCovarianceStaysAsItIs) {
    Eigen::MatrixXd normal = Eigen::MatrixXd::Identity(STATE_SIZE, STATE_SIZE);
    normal(2, 2) = 0.0;
    const Eigen::MatrixXd covariance =
        0.5 * Eigen::MatrixXd::Identity(STATE_SIZE, STATE_SIZE);
    EXPECT_EQ(differential_correction::floored_at_formal(covariance, normal),
              covariance);
}

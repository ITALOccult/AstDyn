/**
 * @file test_reported_uncertainties.cpp
 * @brief ADES uncertainties matched to the observations they belong to.
 */

#include <gtest/gtest.h>

#include <astdyn/observations/ReportedUncertainties.hpp>
#include <filesystem>
#include <fstream>
#include <vector>

using namespace astdyn;
using observations::ReportedUncertainty;

namespace {

/// The G96 observation of (841783) on 2022-09-16 09:51:41.336 UTC, whose
/// 80-column record rounds the time to 0.410895 day.
constexpr double kRecordMjd = 59838.410895;
constexpr double kAdesMjd = 59838.41089509;

observations::OpticalObservation observation_at(double mjd,
                                                const std::string& station) {
    observations::OpticalObservation obs;
    obs.time = time::EpochUTC::from_mjd(mjd);
    obs.observatory_code = station;
    return obs;
}

const std::vector<ReportedUncertainty> kReports = {
    {kAdesMjd, "G96", 0.250, 0.268},
    {kAdesMjd + 0.005, "G96", 0.300, 0.400},
};

}  // namespace

TEST(ReportedUncertainties, NearestReportOfTheSameStationApplies) {
    std::vector observations = {observation_at(kRecordMjd, "G96")};
    EXPECT_EQ(observations::apply_reported_uncertainties(observations,
                                                         kReports),
              1u);
    EXPECT_NEAR(observations[0].sigma_ra.to_arcsec(), 0.250, 1e-12);
    EXPECT_NEAR(observations[0].sigma_dec.to_arcsec(), 0.268, 1e-12);
}

TEST(ReportedUncertainties, SmallSigmasAreRaisedToTheFloor) {
    std::vector observations = {observation_at(kRecordMjd, "I41")};
    const std::vector<ReportedUncertainty> survey = {
        {kAdesMjd, "I41", 0.056, 0.300}};
    observations::apply_reported_uncertainties(observations, survey);
    EXPECT_NEAR(observations[0].sigma_ra.to_arcsec(),
                observations::REPORTED_UNCERTAINTY_FLOOR_ARCSEC, 1e-12);
    EXPECT_NEAR(observations[0].sigma_dec.to_arcsec(), 0.300, 1e-12);
}

TEST(ReportedUncertainties, OtherStationsAndOtherTimesKeepTheirSigmas) {
    std::vector observations = {observation_at(kRecordMjd, "F51"),
                                observation_at(kRecordMjd + 0.001, "G96")};
    const double default_arcsec = observations[0].sigma_ra.to_arcsec();
    EXPECT_EQ(observations::apply_reported_uncertainties(observations,
                                                         kReports),
              0u);
    EXPECT_EQ(observations[1].sigma_ra.to_arcsec(), default_arcsec);
}

TEST(ReportedUncertainties, OwnCovarianceIsKept) {
    std::vector observations = {observation_at(kRecordMjd, "G96")};
    observations[0].radec_covariance_arcsec2 = Eigen::Matrix2d::Identity();
    EXPECT_EQ(observations::apply_reported_uncertainties(observations,
                                                         kReports),
              0u);
}

TEST(ReportedUncertainties, FileKeepsWhatWasWritten) {
    const auto path =
        std::filesystem::temp_directory_path() / "astdyn_reported.rms";
    std::ofstream(path) << observations::format_reported_uncertainties(
        kReports);
    const auto read =
        observations::read_reported_uncertainties(path.string());
    std::filesystem::remove(path);
    ASSERT_EQ(read.size(), kReports.size());
    EXPECT_NEAR(read[0].mjd_utc, kAdesMjd, 1e-7);
    EXPECT_EQ(read[1].station, "G96");
    EXPECT_NEAR(read[1].rms_dec_arcsec, 0.400, 1e-12);
}

TEST(ReportedUncertainties, FileNextToTheObservations) {
    EXPECT_EQ(std::filesystem::path(
                  observations::reported_uncertainties_path("obs/9091.mpc")),
              std::filesystem::path("obs/9091.rms"));
}

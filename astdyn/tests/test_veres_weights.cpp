/**
 * @file test_veres_weights.cpp
 * @brief The a priori sigmas of Veres et al. (2017).
 */

#include <gtest/gtest.h>

#include <astdyn/observations/VeresWeights.hpp>

using namespace astdyn;
using observations::OpticalObservation;
using observations::veres2017_sigma_arcsec;

namespace {

constexpr double MJD_2010 = 55197.0;
constexpr double MJD_2020 = 58849.0;
constexpr double MJD_1920 = 22325.0;

OpticalObservation observation(const std::string& station, char note,
                               char catalog, double mjd) {
    OpticalObservation obs;
    obs.observatory_code = station;
    obs.note2 = std::string(1, note);
    obs.catalog_letter = catalog;
    obs.time = time::EpochUTC::from_mjd(mjd);
    return obs;
}

double sigma_of(const std::string& station, char note, char catalog,
                double mjd) {
    return veres2017_sigma_arcsec(observation(station, note, catalog, mjd));
}

}  // namespace

TEST(VeresWeights, StationsOfTheTablesAndTheirEpochs) {
    EXPECT_DOUBLE_EQ(sigma_of("F51", 'C', 'V', MJD_2020), 0.2);
    EXPECT_DOUBLE_EQ(sigma_of("703", 'C', 'q', MJD_2010), 1.0);
    EXPECT_DOUBLE_EQ(sigma_of("703", 'C', 'q', MJD_2020), 0.8);
    EXPECT_DOUBLE_EQ(sigma_of("568", 'C', 'V', MJD_2020), 0.1);
    EXPECT_DOUBLE_EQ(sigma_of("568", 'C', 'q', MJD_2020), 1.0);
}

TEST(VeresWeights, OtherCcdAndOtherTechniques) {
    EXPECT_DOUBLE_EQ(sigma_of("A00", 'C', 'q', MJD_2020), 1.0);
    EXPECT_DOUBLE_EQ(sigma_of("A00", 'C', ' ', MJD_2020), 1.5);
    EXPECT_DOUBLE_EQ(sigma_of("C57", 'S', 'V', MJD_2020), 1.5);
    EXPECT_DOUBLE_EQ(sigma_of("A00", 'P', ' ', MJD_1920), 5.0);
}

// (76683), 2026-05-24: with Veres sigmas the Gaia FPR points went to 1.5"
// and lost their correlations; the prediction moved 47 km along the track.
TEST(VeresWeights, GaiaFprKeepsItsOwnSigmasAndCorrelation) {
    auto gaia = observation("258", ' ', ' ', MJD_2020);
    gaia.sigma_ra = astrometry::Angle::from_arcsec(0.002);
    gaia.sigma_dec = astrometry::Angle::from_arcsec(0.001);
    gaia.radec_covariance_arcsec2 = Eigen::Matrix2d::Identity() * 1.0e-6;
    std::vector<OpticalObservation> list{gaia};
    EXPECT_EQ(observations::apply_veres2017_sigmas(list), 0);
    EXPECT_DOUBLE_EQ(list[0].sigma_ra.to_arcsec(), 0.002);
    EXPECT_TRUE(list[0].radec_covariance_arcsec2.has_value());
}

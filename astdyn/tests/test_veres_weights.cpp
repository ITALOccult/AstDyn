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

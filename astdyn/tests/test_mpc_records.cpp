/**
 * @file test_mpc_records.cpp
 * @brief MPCReader and RWOReader on the kinds of record they used to read
 *        wrongly: each test is one error found in December 2026 by comparing
 *        the readers with the MPC's own ADES values for 14 objects.
 *
 * Every line is copied from the answer of the MPC observations service
 * (https://data.minorplanetcenter.net/api/get-obs, 2026-12-13) or from the
 * AstDyS .rwo file of the same day; the expected values are the ADES ones of
 * the same observation.
 */

#include <gtest/gtest.h>

#include <astdyn/io/MPCParser.hpp>
#include <astdyn/observations/DefaultObservatories.hpp>
#include <astdyn/observations/MPCReader.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "test_data_path.hpp"

using namespace astdyn::observations;

namespace {

// ADES gives positions to 1e-5 deg, or to the precision of the plate.
constexpr double kAdesRoundingDeg = 0.6e-5;
constexpr double kOldPlateRoundingDeg = 0.006;
constexpr double kOneMetre = 1.0;

const std::string kCeres1899 =
    "00001I99O00F* A1899 07 29.06388 14 18.0     -08 42                      "
    "AN179800";
const std::string kPompeja1929 =
    "00203         A1929 10 05.02994 02 29.3     +18 10               11.4   "
    "R0237094";
const std::string kComet1975 =
    "0067PJ75P010  A1975 08 08.33847 20 51.87    -29 00.9             19.5 N "
    "I2816695";
const std::string kNumberAbove620000 =
    "~0qHjK15BT0K  C2009 11 09.31021 04 27 03.50 +25 58 10.8          20.6 Vo"
    "~3OEG691";
const std::string kProvisionalOnly =
    "     K25F22A  C2012 02 26.40502611 44 01.509+05 26 33.75         23.70GV"
    "~91bcF51";
const std::string kWiseFirst =
    "00001         S2015 04 25.10506 20 33 49.46 -23 33 40.8          12   RL"
    "~1RNEC51";
const std::string kWiseSecond =
    "00001         s2015 04 25.10506 1 + 3769.1505 - 5049.3812 - 2749.9100   "
    "~1RNEC51";
const std::string kRovingFirst =
    "00433         V2023 08 26.19193220 55 41.10 -08 18 29.6          15.1 VV"
    "~7811270";
const std::string kRovingSecond =
    "00433         v2023 08 26.1919321 237.76096  +38.11385      0           "
    "~7811270";
const std::string kReplaced =
    "g0248K10G69T* x2010 04 12.33434 08 15 19.31 +34 50 42.9                L"
    "~0GFeC51";
const std::string kTransitCircle =
    "00433         T1988 08 07.22134501 11 37.361+21 20 55.19         12.77V "
    "CMC05950";
const std::string kRwoRovingFirst =
    " 433       O V   2023 08 26.191932      1.000E-06 20 55 41.100  "
    "1.500E-01    1.200 F    0.000    1.165 -08 18 29.60  1.000E-01    1.200 "
    "F    0.000   -0.274 15.1 V  0.70   3.12   V 270      1.00 1 0";
const std::string kRwoRovingSecond =
    " 433       O v   2023 08 26.19193 237.760960  38.113850      0.0 270";

std::vector<OpticalObservation> read(const std::vector<std::string>& lines) {
    std::string text;
    for (const auto& line : lines) text += line + "\n";
    return MPCReader::parseString(text);
}

OpticalObservation read_one(const std::string& line) {
    const auto observation = MPCReader::parseLine(line);
    if (!observation) throw std::runtime_error("unreadable: " + line);
    return *observation;
}

}  // namespace

// "14 18.0" is 14h 18.0m, not 14h 18m 0s followed by nothing; "20 51.87" was
// read as 20h 51m 0.87s, up to 13' away in RA.
TEST(MpcRecords, DecimalMinutes) {
    const auto ceres = read_one(kCeres1899);
    EXPECT_NEAR(ceres.ra.to_deg(), 214.50, kOldPlateRoundingDeg);
    EXPECT_NEAR(ceres.dec.to_deg(), -8.70, kOldPlateRoundingDeg);
    const auto pompeja = read_one(kPompeja1929);
    EXPECT_NEAR(pompeja.ra.to_deg(), 37.33, kOldPlateRoundingDeg);
    EXPECT_NEAR(pompeja.dec.to_deg(), 18.17, kOldPlateRoundingDeg);
    const auto comet = read_one(kComet1975);
    EXPECT_NEAR(comet.ra.to_deg(), 312.967, kOldPlateRoundingDeg);
    EXPECT_NEAR(comet.dec.to_deg(), -29.015, kOldPlateRoundingDeg);
}

// 620000 and above are written "~" and four base-62 digits.
TEST(MpcRecords, NumberAbove620000) {
    const auto observation = read_one(kNumberAbove620000);
    EXPECT_EQ(observation.object_designation, "(820987)");
    EXPECT_NEAR(observation.ra.to_deg(), 66.76458, kAdesRoundingDeg);
    EXPECT_NEAR(observation.dec.to_deg(), 25.96967, kAdesRoundingDeg);
}

// "0067P" is a comet, not the minor planet 67.
TEST(MpcRecords, NumberedComet) {
    EXPECT_EQ(read_one(kComet1975).object_designation, "67P");
}

TEST(MpcRecords, ProvisionalDesignationIsUnpacked) {
    EXPECT_EQ(read_one(kProvisionalOnly).object_designation, "2025 FA22");
}

// The station of a spacecraft has no coordinates: they are in the second
// record, "- 5049.3812" with blanks after the sign. ADES pos1-3, in km.
TEST(MpcRecords, SpacecraftPositionComesFromTheSecondRecord) {
    const auto observations = read({kWiseFirst, kWiseSecond});
    ASSERT_EQ(observations.size(), 1u);
    EXPECT_EQ(observations[0].observatory_code, "C51");
    ASSERT_TRUE(observations[0].space_observer_gcrf.has_value());
    const auto position_m = observations[0].space_observer_gcrf->to_eigen_si();
    EXPECT_NEAR(position_m.x(), 3769150.5, kOneMetre);
    EXPECT_NEAR(position_m.y(), -5049381.2, kOneMetre);
    EXPECT_NEAR(position_m.z(), -2749910.0, kOneMetre);
}

TEST(MpcRecords, SpacecraftWithoutItsPositionIsDropped) {
    EXPECT_TRUE(read({kWiseFirst}).empty());
    EXPECT_EQ(read({kWiseFirst, kNumberAbove620000}).size(), 1u);
}

// Code 270 has no coordinates: the fit of (433) stopped on it.
TEST(MpcRecords, RovingObserverPlaceComesFromTheSecondRecord) {
    const auto observations = read({kRovingFirst, kRovingSecond});
    ASSERT_EQ(observations.size(), 1u);
    ASSERT_TRUE(observations[0].space_observer_gcrf.has_value());
    const auto position_m = observations[0].space_observer_gcrf->to_eigen_si();
    // Sea level at latitude 38.1 deg: ellipsoid radius 6370.0 km.
    EXPECT_NEAR(position_m.norm(), 6370.0e3, 1.0e3);
}

// The same observation in the two formats gives the same place.
TEST(MpcRecords, RovingObserverOfTheRwoFileAgreesWithTheMpc) {
    std::istringstream rwo(kRwoRovingFirst + "\n" + kRwoRovingSecond + "\n");
    const auto from_rwo = RWOReader::readStream(rwo);
    const auto from_mpc = read({kRovingFirst, kRovingSecond});
    ASSERT_EQ(from_rwo.size(), 1u);
    ASSERT_TRUE(from_rwo[0].space_observer_gcrf.has_value());
    const auto difference_m = from_rwo[0].space_observer_gcrf->to_eigen_si() -
                              from_mpc.at(0).space_observer_gcrf->to_eigen_si();
    EXPECT_LT(difference_m.norm(), kOneMetre);
}

// Note 'x': the observation was replaced by a later measure of the same
// image, which is in the list too.
TEST(MpcRecords, ReplacedObservationIsNotRead) {
    EXPECT_TRUE(read({kReplaced}).empty());
}

// 'T' opens a two-record observation, but is also the note of a transit
// circle, which has one record.
TEST(MpcRecords, TransitCircleHasOneRecord) {
    const auto observations = read({kTransitCircle, kNumberAbove620000});
    ASSERT_EQ(observations.size(), 2u);
    EXPECT_EQ(observations[0].observatory_code, "950");
}

// Letters of https://data.minorplanetcenter.net/api/catalog-codes.
TEST(MpcRecords, CatalogueLettersAreTheOnesOfTheMpc) {
    EXPECT_EQ(read_one(kWiseFirst).catalog, CatalogCode::TWO_MASS);
    EXPECT_EQ(read_one(kNumberAbove620000).catalog, CatalogCode::USNO_B1);
    EXPECT_EQ(read_one(kRovingFirst).catalog, CatalogCode::GAIA_DR2);
    EXPECT_EQ(read_one(kTransitCircle).catalog, CatalogCode::UNKNOWN);
}

// The second parser of the library had the same errors.
TEST(MpcRecords, MpcParserReadsTheSameAsMpcReader) {
    const auto observations = astdyn::io::MPCParser::parse_file(
        kComet1975 + "\n" + kWiseFirst + "\n" + kWiseSecond + "\n" +
        kReplaced + "\n");
    ASSERT_EQ(observations.size(), 2u);
    EXPECT_EQ(observations[0].object_designation, "67P");
    EXPECT_NEAR(observations[0].ra.to_deg(), 312.967, kOldPlateRoundingDeg);
    EXPECT_TRUE(observations[1].space_observer_gcrf.has_value());
}

// The built-in table against the official list: every ground station was in a
// wrong place.
TEST(DefaultObservatories, AgreeWithTheOfficialList) {
    std::ifstream list(astdyn::testing::test_data_file("mpc/ObsCodes.txt"));
    ASSERT_TRUE(list.good());
    std::map<std::string, std::string> official;
    for (std::string line; std::getline(list, line);)
        if (line.size() > 30) official[line.substr(0, 3)] = line;
    for (const auto& station : DEFAULT_OBSERVATORIES) {
        SCOPED_TRACE(station.code);
        const std::string& line = official.at(station.code);
        EXPECT_DOUBLE_EQ(station.lon_deg, std::stod(line.substr(3, 10)));
        EXPECT_DOUBLE_EQ(station.rho_cos, std::stod(line.substr(13, 8)));
        EXPECT_DOUBLE_EQ(station.rho_sin, std::stod(line.substr(21, 9)));
        EXPECT_EQ(line.find(station.name), 30u);
    }
}

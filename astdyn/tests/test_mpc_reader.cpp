/**
 * @file test_mpc_reader.cpp
 * @brief MPCReader on real MPC lines, and on the column header of the
 *        AstDyS .rwo file of (420248) cut to 80 columns.
 *
 * Regression: a line without a readable date left year, month and day
 * uninitialised and still gave an observation, at a date that changed with
 * the build (the column header of the .rwo file counted as an observation
 * or not). The same held for RA and Dec: the second line of a satellite
 * ('s') or roving-observer ('v') observation became an observation with
 * RA/Dec read from the observer's coordinates, and reduced-precision
 * positions ("01 22", no seconds) took whatever the seconds held.
 * Lines from data/apophis_mpc_full.txt, phaethon_mpc_full.txt and
 * vesta_mpc_full.txt (MPC).
 */

#include <gtest/gtest.h>

#include <astdyn/observations/MPCReader.hpp>
#include <cmath>
#include <string>

using astdyn::observations::MPCReader;

namespace {
// Column header of 420248.rwo, columns 2-81.
const std::string kHeaderLine =
    "! Design   K T N YYYY MM DD.dddddddddd   Accuracy HH MM SS.sss  "
    "Accuracy      RM";
// (99942) from L54, data/apophis_mpc_full.txt.
const std::string kObservationLine =
    "99942         C2021 03 02.99960009 40 20.89 -09 57 36.0          15.1 GV"
    "~4cu3L54";
// TESS (C57) observer position for (99942), second line of an 'S' pair.
const std::string kSatellitePositionLine =
    "99942         s2021 03 03.0028411 -149176.794 +314439.545 +26330.9180  "
    " ~6ozAC57";
// Roving observer position for (3200), second line of a 'V' pair.
const std::string kRovingObserverLine =
    "03200         v2002 01 05.08792 1 282.1385   +39.0796     527          "
    "di1635247";
// (4) Vesta, 1957, RA given to the minute.
const std::string kReducedPrecisionLine =
    "00004         A1957 09 26.00000 01 22       -04 12 41.4                 "
    "M2482786";
}  // namespace

TEST(MpcReader, SatellitePositionLineIsNotAnObservation) {
    ASSERT_EQ(kSatellitePositionLine.size(), 80u);
    EXPECT_FALSE(MPCReader::parseLine(kSatellitePositionLine).has_value());
}

TEST(MpcReader, RovingObserverLineIsNotAnObservation) {
    ASSERT_EQ(kRovingObserverLine.size(), 80u);
    EXPECT_FALSE(MPCReader::parseLine(kRovingObserverLine).has_value());
}

TEST(MpcReader, MissingSecondsCountAsZero) {
    ASSERT_EQ(kReducedPrecisionLine.size(), 80u);
    const auto obs = MPCReader::parseLine(kReducedPrecisionLine);
    ASSERT_TRUE(obs.has_value());
    // 01h22m = 20.5 deg; -04 12 41.4 = -4.211500 deg
    EXPECT_NEAR(obs->ra.to_deg(), 20.5, 1e-12);
    EXPECT_NEAR(obs->dec.to_deg(), -(4.0 + 12.0 / 60.0 + 41.4 / 3600.0),
                1e-12);
}

TEST(MpcReader, LineWithoutReadableDateIsRejected) {
    ASSERT_EQ(kHeaderLine.size(), 80u);
    EXPECT_FALSE(MPCReader::parseLine(kHeaderLine).has_value());
}

TEST(MpcReader, ReadsARealLine) {
    ASSERT_EQ(kObservationLine.size(), 80u);
    const auto obs = MPCReader::parseLine(kObservationLine);
    ASSERT_TRUE(obs.has_value());
    // 2021-03-02.99960 UTC = MJD 59275.99960
    EXPECT_NEAR(obs->time.mjd(), 59275.9996, 1e-9);
    EXPECT_NEAR(obs->ra.to_deg(), 15.0 * (9.0 + 40.0 / 60.0 + 20.89 / 3600.0),
                1e-12);
    EXPECT_NEAR(obs->dec.to_deg(), -(9.0 + 57.0 / 60.0 + 36.0 / 3600.0),
                1e-12);
}

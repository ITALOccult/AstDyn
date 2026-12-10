/**
 * @file test_eq1_parser.cpp
 * @brief Object designation read from AstDyS .eq1 (OEF2.0) files.
 *
 * Regression: the name was read only from a "! Object" line, which AstDyS
 * files do not have. The name stayed empty, the app could not find the
 * measured diameter and fell back to the one from H (4.85 km instead of
 * 4.304 km for (9091), duration 0.37 s instead of 0.33 s).
 */

#include <gtest/gtest.h>
#include <astdyn/io/parsers/OrbFitEQ1Parser.hpp>
#include <astdyn/time/TimeScale.hpp>
#include <filesystem>
#include <fstream>

using astdyn::io::parsers::OrbFitEQ1Parser;

namespace {
const char* const HEADER =
    "format  = 'OEF2.0'       ! file format\n"
    "rectype = 'ML'           ! record type (1L/ML)\n"
    "refsys  = ECLM J2000     ! default reference system\n"
    "END_OF_HEADER\n";
const char* const BODY =
    "! Equinoctial elements: a, e*sin(LP), e*cos(LP), tan(i/2)*sin(LN), tan(i/2)*cos(LN), mean long.\n"
    " EQU   2.4422006007606352E+00  -0.127068240804894   0.160903058776970   -0.000117172683929   -0.021044979438539  34.3772845966664\n"
    " MJD     61200.000000000 TDT\n"
    " MAG  14.249  0.150\n";

std::string write_eq1(const std::string& file_name, const std::string& designation_line) {
    const auto path = std::filesystem::temp_directory_path() / file_name;
    std::ofstream(path) << HEADER << designation_line << BODY;
    return path.string();
}
}  // namespace

TEST(Eq1ParserTest, ReadsDesignationLineAfterHeader) {
    const auto path = write_eq1("astdyn_test_designation.eq1", "9091\n");
    EXPECT_EQ(OrbFitEQ1Parser().parse(path).object_name, "9091");
}

TEST(Eq1ParserTest, StripsQuotesFromProvisionalDesignation) {
    const auto path = write_eq1("astdyn_test_provisional.eq1", "'2011JW2'\n");
    EXPECT_EQ(OrbFitEQ1Parser().parse(path).object_name, "2011JW2");
}

TEST(Eq1ParserTest, FallsBackToNumericFileName) {
    const auto path = write_eq1("420248.eq1", "");
    EXPECT_EQ(OrbFitEQ1Parser().parse(path).object_name, "420248");
}

TEST(Eq1ParserTest, DoesNotInventANameFromANonNumericFileName) {
    const auto path = write_eq1("astdyn_test_no_name.eq1", "");
    EXPECT_EQ(OrbFitEQ1Parser().parse(path).object_name, "");
}

TEST(Eq1ParserTest, ElementsAreStillParsed) {
    const auto elements = OrbFitEQ1Parser().parse(write_eq1("astdyn_test_elements.eq1", "9091\n"));
    EXPECT_NEAR(elements.semi_major_axis, 2.4422006007606352, 1e-15);
    EXPECT_NEAR(elements.epoch.mjd(), astdyn::time::tt_to_tdb(61200.0), 1e-12);
}

TEST(Eq1ParserTest, EpochIsConvertedFromTtToTdb) {
    // "MJD 61200 TDT": TDB-TT is +0.7 ms in June 2026, above the 1e-9 day tolerance.
    const auto elements = OrbFitEQ1Parser().parse(write_eq1("astdyn_test_epoch.eq1", "9091\n"));
    const double tdb_minus_tt_ms = (elements.epoch.mjd() - 61200.0) * 86400.0e3;
    EXPECT_NEAR(tdb_minus_tt_ms, 0.72, 0.05);
}

TEST(Eq1ParserTest, EpochFollowsTheTimeScaleOfTheMjdLine) {
    const double mjd = 61200.0;
    const auto tdb_mjd = [](const std::string& line) { return OrbFitEQ1Parser::epoch_from_mjd_line(line)->mjd(); };
    EXPECT_DOUBLE_EQ(tdb_mjd(" 61200.0 TDT"), astdyn::time::tt_to_tdb(mjd));
    EXPECT_DOUBLE_EQ(tdb_mjd(" 61200.0 TT"), astdyn::time::tt_to_tdb(mjd));
    EXPECT_DOUBLE_EQ(tdb_mjd(" 61200.0"), astdyn::time::tt_to_tdb(mjd));
    EXPECT_DOUBLE_EQ(tdb_mjd(" 61200.0 TDB"), mjd);
    EXPECT_DOUBLE_EQ(tdb_mjd(" 61200.0 UTC"), astdyn::time::utc_to_tdb(mjd));
    // UTC is 69.18 s behind TDB in 2026: a scale ignored would be off by that much.
    EXPECT_NEAR((tdb_mjd(" 61200.0 UTC") - mjd) * 86400.0, 69.18, 0.01);
}

TEST(Eq1ParserTest, UnknownTimeScaleIsAnError) {
    EXPECT_THROW(OrbFitEQ1Parser::epoch_from_mjd_line(" 61200.0 GPS"), std::runtime_error);
}

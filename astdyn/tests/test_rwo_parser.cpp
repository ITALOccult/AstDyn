/**
 * @file test_rwo_parser.cpp
 * @brief ParserFactory .rwo parser on real AstDyS observations of (203) Pompeja.
 *
 * Regression: OrbFitRWOParser::parse always threw "not fully implemented".
 */

#include <gtest/gtest.h>
#include <astdyn/io/IParser.hpp>
#include <astdyn/io/parsers/OrbFitRWOParser.hpp>
#include <astdyn/observations/RWOReader.hpp>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace astdyn;

namespace {
std::string fixture() {
    for (const char* dir : {"tests/data/", "../tests/data/", "../../tests/data/"}) {
        const std::string path = std::string(dir) + "pompeja_203_recent100.rwo";
        if (std::ifstream(path).good()) return path;
    }
    if (const char* d = std::getenv("ASTDYN_TEST_DATA")) return std::string(d) + "/pompeja_203_recent100.rwo";
    return {};
}
}  // namespace

TEST(RwoParserTest, ReadsTheSameObservationsAsRwoReader) {
    const std::string path = fixture();
    if (path.empty()) GTEST_SKIP() << "fixture pompeja_203_recent100.rwo not found";
    io::parsers::OrbFitRWOParser parser;
    ASSERT_TRUE(parser.can_handle(path));
    const auto parsed = parser.parse(path);
    const auto reference = observations::RWOReader::readFile(path);
    ASSERT_EQ(parsed.size(), reference.size());
    ASSERT_FALSE(parsed.empty());
    // First line of the file: 2025 01 18.484150, RA 01 20 49.310, Dec +11 31 43.80, code D29
    EXPECT_EQ(parsed.front().obs_code, "D29");
    EXPECT_NEAR(parsed.front().ra * 12.0 / M_PI, 1.0 + 20.0 / 60.0 + 49.310 / 3600.0, 1e-9);
    EXPECT_NEAR(parsed.front().dec * 180.0 / M_PI, 11.0 + 31.0 / 60.0 + 43.80 / 3600.0, 1e-9);
}

TEST(RwoParserTest, HonoursMaxCount) {
    const std::string path = fixture();
    if (path.empty()) GTEST_SKIP() << "fixture pompeja_203_recent100.rwo not found";
    EXPECT_EQ(io::parsers::OrbFitRWOParser().parse(path, 5).size(), 5u);
}

// The .rwo "A" column (astrometry used by AstDyS's own fit) is kept on every
// observation; the fit can then reproduce AstDyS's selection.
TEST(RwoParserTest, KeepsTheAstDySSelectionFlag) {
    const std::string path = fixture();
    if (path.empty()) GTEST_SKIP() << "fixture pompeja_203_recent100.rwo not found";
    const auto observations = observations::RWOReader::readFile(path);
    ASSERT_FALSE(observations.empty());
    int selected = 0, rejected = 0;
    for (const auto& o : observations) {
        ASSERT_TRUE(o.astdys_selected.has_value());
        (*o.astdys_selected ? selected : rejected) += 1;
    }
    // Counted with awk on the fixture: the second-last field of each optical line.
    std::ifstream file(path);
    int expected_selected = 0, expected_rejected = 0;
    for (std::string line; std::getline(file, line);) {
        if (line.size() < 150 || line[0] == '!' || line[11] != 'O') continue;
        std::istringstream tokens(line);
        std::vector<std::string> fields;
        for (std::string f; tokens >> f;) fields.push_back(f);
        (fields[fields.size() - 2] == "1" ? expected_selected : expected_rejected) += 1;
    }
    EXPECT_EQ(selected, expected_selected);
    EXPECT_EQ(rejected, expected_rejected);
}

// An .rwo RMS of 999" means "weighted out" for AstDyS: it must stay 999", not be
// replaced by the 1" default (line of (420248), WISE C51, AstDyS .rwo of 2026-12-06).
TEST(RwoParserTest, KeepsWeightedOutRms) {
    std::istringstream stream(" 420248    O x   2010 04 12.33434       1.000E-05 08 15 19.310  1.500E-01  999.000 F    0.073    0.864 +34 50 42.90  1.000E-01  999.000 F    0.067    0.688                       L C51      0.00 1 0\n");
    const auto observations = observations::RWOReader::readStream(stream);
    ASSERT_EQ(observations.size(), 1u);
    EXPECT_NEAR(observations.front().sigma_dec.to_arcsec(), 999.0, 1e-9);
    EXPECT_NEAR(observations.front().sigma_ra.to_arcsec(), 999.0, 1e-9);
}

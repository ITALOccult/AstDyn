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
#include <string>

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

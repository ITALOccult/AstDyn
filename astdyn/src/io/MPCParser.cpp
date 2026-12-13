/**
 * @file MPCParser.cpp
 * @brief MPC 80-column observation parser.
 */

#include "astdyn/io/MPCParser.hpp"

#include "astdyn/observations/MPCReader.hpp"

namespace astdyn::io {

observations::OpticalObservation MPCParser::parse_line(
    const std::string& line) {
    return observations::MPCReader::parseLine(line).value_or(
        observations::OpticalObservation{});
}

std::vector<observations::OpticalObservation> MPCParser::parse_file(
    const std::string& content) {
    return observations::MPCReader::parseString(content);
}

}  // namespace astdyn::io

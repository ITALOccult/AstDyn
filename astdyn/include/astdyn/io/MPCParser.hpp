/**
 * @file MPCParser.hpp
 * @brief MPC 80-column observation parser.
 */

#ifndef ASTDYN_IO_MPC_PARSER_HPP
#define ASTDYN_IO_MPC_PARSER_HPP

#include "astdyn/observations/Observation.hpp"
#include <string>
#include <vector>

namespace astdyn::io {

/**
 * @brief MPC (Minor Planet Center) 80-column format, read by
 *        observations::MPCReader.
 */
class MPCParser {
public:
    /**
     * @brief Parse a single MPC line.
     * @param line 80-char line.
     * @return The observation, or an empty one when the line is not readable.
     */
    static observations::OpticalObservation parse_line(const std::string& line);

    /**
     * @brief Parse a multi-line MPC file.
     * @param content File content.
     * @return Observations, with the observer's place for satellites and
     *         roving observers; unreadable lines are skipped.
     */
    static std::vector<observations::OpticalObservation> parse_file(
        const std::string& content);
};

}  // namespace astdyn::io

#endif  // ASTDYN_IO_MPC_PARSER_HPP

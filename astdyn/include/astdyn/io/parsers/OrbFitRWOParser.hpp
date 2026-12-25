#ifndef ASTDYN_IO_PARSERS_ORBFITRWOPARSER_HPP
#define ASTDYN_IO_PARSERS_ORBFITRWOPARSER_HPP

#include "astdyn/io/IParser.hpp"
#include "astdyn/observations/RWOReader.hpp"

namespace astdyn::io::parsers {

/**
 * @brief Parser for OrbFit .rwo files, built on observations::RWOReader.
 *
 * It used to throw "not fully implemented" on every call, so ParserFactory
 * created a .rwo parser that never worked.
 */
class OrbFitRWOParser : public IObservationParser {
public:
    std::vector<OpticalObservation> parse(const std::string& filepath,
                                          size_t max_count = 0) override {
        std::vector<OpticalObservation> out;
        for (const auto& obs : observations::RWOReader::readFile(filepath)) {
            if (max_count != 0 && out.size() >= max_count) break;
            out.push_back({{obs.object_designation, obs.time, obs.ra.to_rad(),
                            obs.dec.to_rad()},
                           obs.magnitude.value_or(0.0),
                           obs.observatory_code,
                           obs.sigma_ra.to_arcsec(),
                           obs.sigma_dec.to_arcsec()});
        }
        return out;
    }

    std::string name() const override { return "OrbFit RWO Parser"; }

    bool can_handle(const std::string& filepath) const override {
        return filepath.ends_with(".rwo");
    }
};

}  // namespace astdyn::io::parsers

#endif  // ASTDYN_IO_PARSERS_ORBFITRWOPARSER_HPP

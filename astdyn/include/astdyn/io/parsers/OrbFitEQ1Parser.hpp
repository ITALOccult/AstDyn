#ifndef ASTDYN_IO_PARSERS_ORBFITEQ1PARSER_HPP
#define ASTDYN_IO_PARSERS_ORBFITEQ1PARSER_HPP

#include "astdyn/io/IParser.hpp"
#include "astdyn/time/TimeScale.hpp"
#include "astdyn/core/Constants.hpp"
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <cctype>
#include <optional>
#include <stdexcept>

namespace astdyn::io::parsers {

namespace eq1_text {

/// Line without leading and trailing whitespace.
inline std::string trimmed(const std::string& line) {
    std::string text = line;
    text.erase(0, text.find_first_not_of(" \t\r\n"));
    text.erase(text.find_last_not_of(" \t\r\n") + 1);
    return text;
}

/// Text after a three-letter keyword (EQU, MJD, MAG).
inline std::string after_keyword(const std::string& line) {
    const std::string keyword = "EQU";
    return line.substr(keyword.size());
}

/// Angle in [0, 2 pi).
inline double normalized_angle(double ang) {
    while (ang < 0) ang += 2.0 * M_PI;
    while (ang >= 2.0 * M_PI) ang -= 2.0 * M_PI;
    return ang;
}

/// The numbers of an EQU line, in the order of the file.
struct EquinoctialLine {
    double a = 0.0;           ///< semi-major axis [AU]
    double h = 0.0;           ///< e sin(longitude of perihelion)
    double k = 0.0;           ///< e cos(longitude of perihelion)
    double p = 0.0;           ///< tan(i/2) sin(node)
    double q = 0.0;           ///< tan(i/2) cos(node)
    double lambda_deg = 0.0;  ///< mean longitude, in DEGREES
};

/// The numbers after the EQU keyword; empty when they are not six.
inline std::optional<EquinoctialLine> equinoctial_line(
    const std::string& values) {
    std::istringstream iss(values);
    EquinoctialLine line;
    if (!(iss >> line.a >> line.h >> line.k >> line.p >> line.q >>
          line.lambda_deg))
        return std::nullopt;
    return line;
}

}  // namespace eq1_text

/** @brief Reading of the single lines of an OrbFit .eq1 file. */
class OrbFitEQ1Lines {
public:
    using OrbitalElements = IOrbitParser::OrbitalElements;

    /// What has been seen so far in the file.
    struct RecordState {
        std::string designation;
        bool is_after_header = false;
    };

    /// Applies one trimmed line of the file to @p elem.
    static void read_line(const std::string& line, RecordState& state,
                          OrbitalElements& elem) {
        if (line == "END_OF_HEADER") {
            state.is_after_header = true;
        } else if (state.is_after_header && state.designation.empty() &&
                   is_designation_line(line)) {
            // OEF2.0: the record starts with the designation line ("9091").
            state.designation = unquote(line);
        } else {
            read_keyword_line(line, elem);
        }
    }

    /// Object name, elements, epoch and magnitude lines.
    static void read_keyword_line(const std::string& line,
                                  OrbitalElements& elem) {
        const std::string object_tag = "! Object";
        if (line.starts_with(object_tag)) {
            elem.object_name = line.substr(object_tag.size());
            elem.object_name.erase(0, elem.object_name.find_first_not_of(" "));
        } else if (line.starts_with("EQU")) {
            apply_equinoctial(eq1_text::after_keyword(line), elem);
        } else if (line.starts_with("MJD")) {
            if (auto epoch = epoch_from_mjd_line(eq1_text::after_keyword(line)))
                elem.epoch = *epoch;
        } else if (line.starts_with("MAG")) {
            std::istringstream iss(eq1_text::after_keyword(line));
            iss >> elem.magnitude >> elem.mag_slope;
        }
    }

    /// Equinoctial "a h k p q lambda[deg]" to Keplerian elements.
    static void apply_equinoctial(const std::string& values,
                                  OrbitalElements& elem) {
        const auto line = eq1_text::equinoctial_line(values);
        if (!line) return;
        const double node = std::atan2(line->p, line->q);
        const double w_bar = std::atan2(line->h, line->k);
        elem.semi_major_axis = line->a;
        elem.eccentricity = std::sqrt(line->h * line->h + line->k * line->k);
        elem.inclination =
            2.0 * std::atan(std::sqrt(line->p * line->p + line->q * line->q));
        elem.longitude_asc_node = eq1_text::normalized_angle(node);
        elem.argument_perihelion = eq1_text::normalized_angle(w_bar - node);
        // The mean longitude is in DEGREES, w_bar in radians: without the
        // conversion M was off by tens of degrees ((26224) 1997 XF2: 259.3
        // instead of 239.0) and every prediction started from another orbit.
        elem.mean_anomaly = eq1_text::normalized_angle(
            line->lambda_deg * M_PI / constants::HALF_TURN_DEG - w_bar);
    }

    /**
     * Epoch of an "MJD <value> <scale>" line, in TDB. AstDyS writes TDT (= TT):
     * taken as TDB it shifted the orbit by TDB-TT (0.7 ms at MJD 61200, 7 m on
     * (420248)). The scale is read, not assumed; a line without one is TT, as
     * OrbFit writes, and an unknown scale is an error rather than a guess.
     */
    static std::optional<time::EpochTDB> epoch_from_mjd_line(
        const std::string& rest_of_line) {
        std::istringstream iss(rest_of_line);
        double mjd = 0.0;
        if (!(iss >> mjd)) return std::nullopt;
        std::string scale;
        iss >> scale;
        if (scale.empty() || scale == "TDT" || scale == "TT")
            return time::EpochTDB::from_mjd(time::tt_to_tdb(mjd));
        if (scale == "TDB") return time::EpochTDB::from_mjd(mjd);
        if (scale == "UTC")
            return time::EpochTDB::from_mjd(time::utc_to_tdb(mjd));
        throw std::runtime_error("EQ1: unknown time scale '" + scale +
                                 "' on the MJD line");
    }

    /** Designation line of an OEF2.0 record: not a comment, not a keyword. */
    static bool is_designation_line(const std::string& trimmed) {
        if (trimmed.empty() || trimmed.starts_with("!")) return false;
        for (const char* keyword : {"EQU", "KEP", "CAR", "COM", "MJD", "MAG",
                                    "LSP", "COV", "NOR", "RMS", "EIG", "WEA"}) {
            if (trimmed.starts_with(keyword)) return false;
        }
        return trimmed.find('=') == std::string::npos;
    }

    static std::string unquote(std::string text) {
        std::erase(text, '\'');
        return text;
    }
};

/**
 * @brief Parser for OrbFit .eq1 files (OEF2.0 format)
 */
class OrbFitEQ1Parser : public IOrbitParser, public OrbFitEQ1Lines {
public:
    using OrbitalElements = IOrbitParser::OrbitalElements;
    OrbitalElements parse(const std::string& filepath) override {
        std::ifstream file(filepath);
        if (!file.is_open())
            throw std::runtime_error("Could not open EQ1 file: " + filepath);

        OrbitalElements elem;
        RecordState state;
        std::string line;
        while (std::getline(file, line))
            read_line(eq1_text::trimmed(line), state, elem);
        if (elem.object_name.empty()) elem.object_name = state.designation;
        if (elem.object_name.empty())
            elem.object_name = numeric_file_stem(filepath);
        return elem;
    }

    std::string name() const override { return "OrbFit EQ1 Parser (OEF2.0)"; }

    /** "…/9091.eq1" -> "9091"; anything that is not a plain number -> "". */
    static std::string numeric_file_stem(const std::string& filepath) {
        const auto slash = filepath.find_last_of("/\\");
        std::string stem =
            filepath.substr(slash == std::string::npos ? 0 : slash + 1);
        stem = stem.substr(0, stem.find('.'));
        const bool is_number =
            !stem.empty() && std::all_of(stem.begin(), stem.end(), ::isdigit);
        return is_number ? stem : std::string();
    }

    bool can_handle(const std::string& filepath) const override {
        return filepath.ends_with(".eq1") || filepath.ends_with(".oel");
    }
};

}  // namespace astdyn::io::parsers

#endif  // ASTDYN_IO_PARSERS_ORBFITEQ1PARSER_HPP

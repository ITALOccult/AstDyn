#ifndef ASTDYN_IO_PARSERS_ORBFITEQ1PARSER_HPP
#define ASTDYN_IO_PARSERS_ORBFITEQ1PARSER_HPP

#include "astdyn/io/IParser.hpp"
#include "astdyn/time/TimeScale.hpp"
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <cctype>
#include <optional>
#include <stdexcept>

namespace astdyn::io::parsers {

/**
 * @brief Parser for OrbFit .eq1 files (OEF2.0 format)
 */
class OrbFitEQ1Parser : public IOrbitParser {
public:
    OrbitalElements parse(const std::string& filepath) override {
        std::ifstream file(filepath);
        if (!file.is_open())
            throw std::runtime_error("Could not open EQ1 file: " + filepath);

        OrbitalElements elem;
        std::string line;
        std::string designation;
        bool is_after_header = false;

        while (std::getline(file, line)) {
            // Trim leading/trailing whitespace for easier detection
            std::string trimmed = line;
            trimmed.erase(0, trimmed.find_first_not_of(" \t\r\n"));
            trimmed.erase(trimmed.find_last_not_of(" \t\r\n") + 1);

            if (trimmed == "END_OF_HEADER") {
                is_after_header = true;
            } else if (is_after_header && designation.empty() &&
                       is_designation_line(trimmed)) {
                // OEF2.0: the record starts with the designation line ("9091").
                designation = unquote(trimmed);
            } else if (trimmed.starts_with("! Object")) {
                elem.object_name = trimmed.substr(8);
                elem.object_name.erase(0,
                                       elem.object_name.find_first_not_of(" "));
            } else if (trimmed.starts_with("EQU")) {
                std::istringstream iss(trimmed.substr(3));
                double a, h, k, p, q, lambda;
                if (iss >> a >> h >> k >> p >> q >> lambda) {
                    elem.semi_major_axis = a;
                    // Equinoctial to Keplerian conversion
                    double e = std::sqrt(h * h + k * k);
                    double i = 2.0 * std::atan(std::sqrt(p * p + q * q));
                    double Omega = std::atan2(p, q);
                    double w_bar = std::atan2(h, k);
                    double omega = w_bar - Omega;
                    // La longitudine media nel file e' in GRADI, mentre w_bar
                    // esce da atan2 in radianti: senza conversione M risultava
                    // sbagliata di decine di gradi (per (26224) 1997 XF2:
                    // 259.3 invece di 239.0), e ogni predizione partiva da
                    // un'orbita diversa da quella degli elementi.
                    double M = lambda * M_PI / 180.0 - w_bar;

                    // Normalize angles
                    auto norm = [](double ang) {
                        while (ang < 0) ang += 2.0 * M_PI;
                        while (ang >= 2.0 * M_PI) ang -= 2.0 * M_PI;
                        return ang;
                    };

                    elem.eccentricity = e;
                    elem.inclination = i;
                    elem.longitude_asc_node = norm(Omega);
                    elem.argument_perihelion = norm(omega);
                    elem.mean_anomaly = norm(M);
                }
            } else if (trimmed.starts_with("MJD")) {
                if (auto epoch = epoch_from_mjd_line(trimmed.substr(3)))
                    elem.epoch = *epoch;
            } else if (trimmed.starts_with("MAG")) {
                std::istringstream iss(trimmed.substr(3));
                iss >> elem.magnitude >> elem.mag_slope;
            }
        }
        if (elem.object_name.empty()) elem.object_name = designation;
        if (elem.object_name.empty())
            elem.object_name = numeric_file_stem(filepath);
        return elem;
    }

    std::string name() const override { return "OrbFit EQ1 Parser (OEF2.0)"; }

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

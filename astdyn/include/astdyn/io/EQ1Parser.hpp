#pragma once

#include "astdyn/core/Constants.hpp"
#include "astdyn/time/epoch.hpp"
#include <string>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cmath>

namespace astdyn {
namespace io {

/** @brief Reading of the single lines of an .eq1 record. */
class EQ1Lines {
public:
    /// Object, epoch and the elements a, h, k.
    struct EquinoctialShape {
        std::string object_name;  ///< Object designation
        time::EpochTDB epoch;     ///< Epoch (EpochTDB)
        double a;                 ///< Semi-major axis (AU)
        double h;                 ///< e·sin(ϖ) where ϖ = ω + Ω
        double k;                 ///< e·cos(ϖ)
    };

    /**
     * @brief Equinoctial orbital elements
     */
    struct EquinoctialElements : EquinoctialShape {
        double p;                 ///< tan(i/2)·sin(Ω)
        double q;                 ///< tan(i/2)·cos(Ω)
        double lambda;            ///< Mean longitude λ = M + ω + Ω (degrees)

        // Optional
        double magnitude = 0.0;  ///< Absolute magnitude
        double mag_slope = 0.0;  ///< Magnitude slope parameter
    };

protected:
    enum class LineAction { next, stop };

    struct ParseState {
        EquinoctialElements elem;
        bool has_object = false;
        bool has_equ = false;
        bool has_mjd = false;
    };

    /// Empty, comment or header line.
    static bool is_skipped(const std::string& line) {
        if (line.empty() || line[0] == '!') return true;
        for (const char* header : {"format", "rectype", "refsys",
                                   "END_OF_HEADER"})
            if (line.find(header) != std::string::npos) return true;
        return false;
    }

    /// Line starting with @p keyword (after at most one space).
    static bool has_keyword(const std::string& line,
                            const std::string& keyword) {
        return line.find(keyword) == 0 || line.find(" " + keyword) == 0;
    }

    /// The text following @p keyword.
    static std::istringstream after_keyword(const std::string& line,
                                            const std::string& keyword) {
        return std::istringstream(
            line.substr(line.find(keyword) + keyword.size()));
    }

    static void read_equ(ParseState& st, const std::string& line) {
        auto iss = after_keyword(line, "EQU");
        EquinoctialElements& e = st.elem;
        if (!(iss >> e.a >> e.h >> e.k >> e.p >> e.q >> e.lambda))
            throw std::runtime_error("Failed to parse EQU line: " + line);
        st.has_equ = true;
    }

    static void read_mjd(ParseState& st, const std::string& line) {
        auto iss = after_keyword(line, "MJD");
        std::string tdt_str;
        double mjd_val;
        if (!(iss >> mjd_val >> tdt_str))
            throw std::runtime_error("Failed to parse MJD line: " + line);
        st.elem.epoch = time::EpochTDB::from_mjd(mjd_val);
        st.has_mjd = true;
    }

    /// Reads an EQU, MJD or MAG line; false for any other line.
    static bool read_keyword_line(ParseState& st, const std::string& line) {
        if (has_keyword(line, "EQU")) {
            read_equ(st, line);
        } else if (has_keyword(line, "MJD")) {
            read_mjd(st, line);
        } else if (has_keyword(line, "MAG")) {
            after_keyword(line, "MAG") >> st.elem.magnitude >>
                st.elem.mag_slope;
        } else {
            return false;
        }
        return true;
    }

    static LineAction read_line(ParseState& st, const std::string& line) {
        if (is_skipped(line)) return LineAction::next;
        if (!st.has_object) {
            std::istringstream(line) >> st.elem.object_name;
            st.has_object = true;
            return LineAction::next;
        }
        if (read_keyword_line(st, line)) return LineAction::next;
        // Stop after getting all required data
        if (st.has_equ && st.has_mjd) return LineAction::stop;
        return LineAction::next;
    }
};

/**
 * @brief Parser for OrbFit .eq1 equinoctial element files (OEF2.0 format)
 */
class EQ1Parser : public EQ1Lines {
public:
    /**
     * @brief Keplerian elements (AU, radians in [0, 2π)).
     */
    struct KeplerianElements {
        double a, e, i, Omega, omega, M;
    };

    /**
     * @brief Parse equinoctial elements from an input stream
     *
     * @param stream Input stream containing .eq1 content
     * @return Equinoctial elements
     * @throws std::runtime_error if parsing fails
     */
    static EquinoctialElements parse_stream(std::istream& stream) {
        ParseState st;
        std::string line;
        while (std::getline(stream, line))
            if (read_line(st, line) == LineAction::stop) break;
        if (!st.has_object)
            throw std::runtime_error("No object name found in stream");
        if (!st.has_equ)
            throw std::runtime_error("No EQU line found in stream");
        if (!st.has_mjd)
            throw std::runtime_error("No MJD line found in stream");
        return st.elem;
    }

    /**
     * @brief Parse .eq1 file
     *
     * Supports OEF2.0 format from AstDyS/OrbFit.
     *
     * @param filepath Path to .eq1 file
     * @return Equinoctial elements
     * @throws std::runtime_error if file cannot be parsed
     */
    static EquinoctialElements parse(const std::string& filepath) {
        std::ifstream file(filepath);
        if (!file.is_open()) {
            throw std::runtime_error("Cannot open file: " + filepath);
        }
        return parse_stream(file);
    }

    /**
     * @brief Convert equinoctial elements to Keplerian
     *
     * @param equ Equinoctial elements
     * @return Keplerian elements (angles in radians)
     */
    static KeplerianElements equinoctial_to_keplerian(
        const EquinoctialElements& equ) {
        KeplerianElements kep;
        kep.a = equ.a;
        kep.e = std::sqrt(equ.h * equ.h + equ.k * equ.k);
        const double tan_half_i = std::sqrt(equ.p * equ.p + equ.q * equ.q);
        kep.i = 2.0 * std::atan(tan_half_i);
        kep.Omega = positive_angle(std::atan2(equ.p, equ.q));
        // Argument of perihelion + longitude of ascending node
        const double omega_plus_Omega =
            positive_angle(std::atan2(equ.h, equ.k));
        kep.omega = positive_angle(omega_plus_Omega - kep.Omega);
        kep.M = equ.lambda * constants::DEG_TO_RAD - omega_plus_Omega;
        while (kep.M < 0) kep.M += constants::TWO_PI;
        while (kep.M >= constants::TWO_PI) kep.M -= constants::TWO_PI;
        return kep;
    }

private:
    /// Angle plus one turn when negative.
    static double positive_angle(double angle_rad) {
        if (angle_rad < 0) angle_rad += constants::TWO_PI;
        return angle_rad;
    }
};

}  // namespace io
}  // namespace astdyn

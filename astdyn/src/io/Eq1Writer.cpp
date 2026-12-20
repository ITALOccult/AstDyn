/**
 * @file Eq1Writer.cpp
 * @brief OEF2.0 .eq1 writer.
 */
#include "astdyn/io/Eq1Writer.hpp"

#include <cstdio>
#include <sstream>

#include "Eq1WriterConstants.hpp"
#include "astdyn/core/Dimensions.hpp"

namespace astdyn::io {
namespace {

using eq1_writer::COV_VALUES_PER_LINE;

std::string exact(double value) {
    char text[eq1_writer::VALUE_BUFFER_SIZE];
    std::snprintf(text, sizeof text, "%24.16E", value);
    return text;
}

std::string header_of(const std::string& name) {
    return "format  = 'OEF2.0'       ! file format\n"
           "rectype = 'ML'           ! record type (1L/ML)\n"
           "refsys  = ECLM J2000     ! default reference system\n"
           "END_OF_HEADER\n" +
           name + "\n";
}

int covariance_dimension(const AstDysOrbit& orbit) {
    const auto rows = orbit.extended_covariance.rows();
    return rows > STATE_SIZE ? static_cast<int>(rows) : STATE_SIZE;
}

/// LSP always, as AstDyS writes it; NGR with a non-gravitational model.
std::string nongrav_records(const AstDysOrbit& orbit) {
    std::ostringstream out;
    out << "! Non-gravitational parameters: model used, number of model "
           "parameters, dimension, list of solve for parameters\n LSP   "
        << orbit.nongrav_model << "  " << orbit.nongrav_values.size()
        << "    " << covariance_dimension(orbit);
    for (int solved : orbit.nongrav_solved) out << "    " << solved;
    out << "\n";
    if (orbit.nongrav_values.empty()) return out.str();
    out << "! Area-to-mass ratio [m^2/t], Yarkovsky parameter "
           "[1E-10 au/day^2]\n NGR";
    for (double value : orbit.nongrav_values) out << exact(value);
    return out.str() + "\n";
}

std::string element_records(const AstDysOrbit& orbit) {
    std::ostringstream out;
    out << " EQU";
    for (int i = 0; i < STATE_SIZE; ++i) out << exact(orbit.elements(i));
    out << "\n MJD" << exact(orbit.epoch_mjd_tt) << " TDT\n";
    if (orbit.has_magnitude)
        out << " MAG" << exact(orbit.h_mag) << exact(orbit.g_slope) << "\n";
    return out.str() + nongrav_records(orbit);
}

std::string covariance_records(const AstDysOrbit& orbit) {
    if (orbit.covariance.isZero(0.0)) return {};
    const int dimension = covariance_dimension(orbit);
    const Eigen::MatrixXd covariance =
        dimension > STATE_SIZE ? orbit.extended_covariance
                               : Eigen::MatrixXd(orbit.covariance);
    std::ostringstream out;
    int written = 0;
    for (int i = 0; i < dimension; ++i)
        for (int j = i; j < dimension; ++j) {
            if (written % COV_VALUES_PER_LINE == 0)
                out << (written ? "\n" : "") << " COV";
            out << exact(covariance(i, j));
            ++written;
        }
    return out.str() + "\n";
}

}  // namespace

std::string format_eq1(const std::string& name, const AstDysOrbit& orbit,
                       const std::vector<std::string>& comments) {
    std::string text = header_of(name);
    for (const auto& line : comments) text += "! " + line + "\n";
    return text + element_records(orbit) + covariance_records(orbit);
}

}  // namespace astdyn::io

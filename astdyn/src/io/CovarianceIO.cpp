#include "astdyn/io/CovarianceIO.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "CovarianceIOConstants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/io/PathUtils.hpp"

namespace astdyn::io {
namespace {

using namespace covariance_io;
using Matrix6d = Eigen::Matrix<double, STATE_SIZE, STATE_SIZE>;

std::ifstream open_or_throw(const std::string& path) {
    std::ifstream file(expand_home(path));
    if (!file.is_open()) {
        throw std::runtime_error("CovarianceIO: cannot open file " + path);
    }
    return file;
}

/// What the records of an .eq1 file give, before validation.
struct Eq1Records {
    AstDysOrbit orbit;
    std::vector<double> cov_values;
    bool has_elements = false;
};

void read_values(std::stringstream& ss, std::vector<double>& values) {
    double v;
    while (ss >> v) values.push_back(v);
}

/// RMS/EIG/WEA are commented out by AstDyS and start with '!', so the tag
/// test skips them; NOR is the normal matrix, not needed.
void read_record(const std::string& line, Eq1Records& records) {
    std::stringstream ss(line);
    std::string tag;
    if (!(ss >> tag)) return;
    AstDysOrbit& orb = records.orbit;
    if (tag == "EQU") {
        for (int i = 0; i < STATE_SIZE; ++i) ss >> orb.elements(i);
        records.has_elements = true;
    } else if (tag == "MJD") {
        ss >> orb.epoch_mjd_tt;  // the trailing "TDT" is left in the stream
    } else if (tag == "MAG") {
        orb.has_magnitude = static_cast<bool>(ss >> orb.h_mag >> orb.g_slope);
    } else if (tag == "COV") {
        read_values(ss, records.cov_values);
    }
}

Matrix6d from_upper_triangle(const std::vector<double>& values) {
    Matrix6d cov = Matrix6d::Zero();
    int k = 0;
    for (int i = 0; i < STATE_SIZE; ++i) {
        for (int j = i; j < STATE_SIZE; ++j) {  // UPPER triangle, row by row
            cov(i, j) = values[k];
            cov(j, i) = values[k];
            ++k;
        }
    }
    return cov;
}

Matrix6d from_full_matrix(const std::vector<double>& values) {
    Matrix6d cov = Matrix6d::Zero();
    for (int i = 0; i < STATE_SIZE; ++i)
        for (int j = 0; j < STATE_SIZE; ++j)
            cov(i, j) = values[i * STATE_SIZE + j];
    return cov;
}

/// Values of one line of a bare covariance file, after an optional COV or
/// COR tag; commas and semicolons separate values too.
void append_line_values(const std::string& line, std::vector<double>& values) {
    std::stringstream ss(line);
    std::string first;
    std::streampos save = ss.tellg();
    const bool is_tagged = ss >> first && (first == "COV" || first == "COR");
    if (!is_tagged) {
        ss.clear();
        ss.seekg(save);
    }
    double val;
    while (ss >> val) {
        values.push_back(val);
        if (ss.peek() == ',' || ss.peek() == ';') ss.ignore();
    }
}

bool is_comment_or_blank(const std::string& line) {
    return line.empty() || line[0] == '!' || line[0] == '#';
}

}  // namespace

AstDysOrbit CovarianceIO::read_eq1(const std::string& path) {
    std::ifstream file = open_or_throw(path);
    Eq1Records records;
    std::string line;
    while (std::getline(file, line)) read_record(line, records);
    if (!records.has_elements) {
        throw std::runtime_error("CovarianceIO: no EQU record in " + path);
    }
    const auto& values = records.cov_values;
    // check_covariance must not see the Zero matrix of an orbit without
    // COV records: it is not positive definite.
    if (values.empty()) return records.orbit;
    if (values.size() != UPPER_TRIANGLE_VALUES) {
        throw std::runtime_error("CovarianceIO: expected 21 COV values in " +
                                 path + ", found " +
                                 std::to_string(values.size()));
    }
    records.orbit.covariance = from_upper_triangle(values);
    check_covariance(records.orbit.covariance);
    return records.orbit;
}

void CovarianceIO::to_si(AstDysOrbit& orb) {
    Eigen::Matrix<double, STATE_SIZE, 1> d;
    d << kAuKm, 1.0, 1.0, 1.0, 1.0, kDegToRad;
    orb.elements = orb.elements.cwiseProduct(d);
    orb.covariance = d.asDiagonal() * orb.covariance * d.asDiagonal();
}

void CovarianceIO::check_covariance(const Matrix6d& C) {
    if (!C.isApprox(C.transpose(), SYMMETRY_TOLERANCE)) {
        throw std::runtime_error("CovarianceIO: matrix is not symmetric");
    }
    Eigen::SelfAdjointEigenSolver<Matrix6d> es(C);
    if (es.eigenvalues().minCoeff() <= 0.0) {
        throw std::runtime_error(
            "CovarianceIO: matrix is not positive definite (smallest "
            "eigenvalue " +
            std::to_string(es.eigenvalues().minCoeff()) +
            "); the triangle ordering of the input is the usual cause");
    }
}

Matrix6d CovarianceIO::read_file(const std::string& path) {
    std::ifstream file = open_or_throw(path);
    std::vector<double> values;
    std::string line;
    while (std::getline(file, line))
        if (!is_comment_or_blank(line)) append_line_values(line, values);
    Matrix6d cov;
    if (values.size() == FULL_MATRIX_VALUES) {
        cov = from_full_matrix(values);
    } else if (values.size() == UPPER_TRIANGLE_VALUES) {
        cov = from_upper_triangle(values);  // as AstDyS writes it
    } else {
        throw std::runtime_error("CovarianceIO: expected 21 or 36 values in " +
                                 path + ", found " +
                                 std::to_string(values.size()));
    }
    check_covariance(cov);
    return cov;
}

}  // namespace astdyn::io

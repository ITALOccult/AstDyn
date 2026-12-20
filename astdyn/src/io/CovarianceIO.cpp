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
    int dimension = STATE_SIZE;  ///< of the covariance, LSP record
    bool has_elements = false;
};

void read_values(std::stringstream& ss, std::vector<double>& values) {
    double v;
    while (ss >> v) values.push_back(v);
}

/// LSP: model, number of its parameters, dimension of the covariance, then
/// the fitted parameters.
void read_lsp(std::stringstream& ss, Eq1Records& records) {
    int parameter_count = 0;
    ss >> records.orbit.nongrav_model >> parameter_count >> records.dimension;
    for (int solved; ss >> solved;)
        records.orbit.nongrav_solved.push_back(solved);
}

/// COV, and the LSP and NGR of a non-gravitational model.
void read_list_record(const std::string& tag, std::stringstream& ss,
                      Eq1Records& records) {
    if (tag == "COV") read_values(ss, records.cov_values);
    if (tag == "LSP") read_lsp(ss, records);
    if (tag == "NGR") read_values(ss, records.orbit.nongrav_values);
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
    } else {
        read_list_record(tag, ss, records);
    }
}

Eigen::MatrixXd from_upper_triangle(const std::vector<double>& values,
                                    int dimension = STATE_SIZE) {
    Eigen::MatrixXd cov = Eigen::MatrixXd::Zero(dimension, dimension);
    int k = 0;
    for (int i = 0; i < dimension; ++i) {
        for (int j = i; j < dimension; ++j) {  // UPPER triangle, row by row
            cov(i, j) = values[k];
            cov(j, i) = values[k];
            ++k;
        }
    }
    return cov;
}

std::size_t upper_triangle_size(int dimension) {
    return static_cast<std::size_t>(dimension * (dimension + 1) / 2);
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

/// The COV values as the covariance of the elements and, with a
/// non-gravitational model (dimension above 6), of its parameters too.
void store_covariance(Eq1Records& records, const std::string& path) {
    const auto& values = records.cov_values;
    const int dimension = records.dimension;
    const std::size_t expected = upper_triangle_size(dimension);
    if (dimension < STATE_SIZE || values.size() != expected)
        throw std::runtime_error(
            "CovarianceIO: expected " + std::to_string(expected) +
            " COV values in " + path + ", found " +
            std::to_string(values.size()));
    const Eigen::MatrixXd full = from_upper_triangle(values, dimension);
    records.orbit.covariance = full.topLeftCorner<STATE_SIZE, STATE_SIZE>();
    if (dimension > STATE_SIZE) records.orbit.extended_covariance = full;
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
    // check_covariance must not see the Zero matrix of an orbit without
    // COV records: it is not positive definite.
    if (records.cov_values.empty()) return records.orbit;
    store_covariance(records, path);
    check_covariance(records.orbit.covariance);
    return records.orbit;
}

std::optional<double> AstDysOrbit::yarkovsky_a2_au_d2() const {
    if (nongrav_model != ORBFIT_YARKOVSKY_MODEL ||
        nongrav_values.size() < ORBFIT_YARKOVSKY_VALUES)
        return std::nullopt;
    return nongrav_values[ORBFIT_A2_INDEX] * ORBFIT_A2_UNIT_AU_D2;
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

#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "element_partials.h"
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace orbfit {

/// How one element is printed: label, digits, scale to the printed unit.
struct ElementRow {
    const char* name;
    int precision;
    double scale;
    const char* unit;
};

/// Rows of FitResult::print, in the order of element_array.
inline const ElementRow FIT_ELEMENT_ROWS[ELEMENT_COUNT] = {
    {"a", FIT_DISTANCE_PRECISION, 1.0, " AU"},
    {"e", FIT_DISTANCE_PRECISION, 1.0, ""},
    {"i", FIT_ANGLE_PRECISION, RAD2DEG, " deg"},
    {"Omega", FIT_ANGLE_PRECISION, RAD2DEG, " deg"},
    {"omega", FIT_ANGLE_PRECISION, RAD2DEG, " deg"},
    {"M0", FIT_ANGLE_PRECISION, RAD2DEG, " deg"}};

/// Elements fitted and their uncertainty.
struct FitSolution {
    OrbitalElements elements;
    Matrix covariance;  // 6×6 covariance in element space
    Matrix normal;      // 6×6 normal matrix (C^-1)
};

/// Result of the differential corrections.
struct FitResult : FitSolution {
    double rms;         // weighted RMS [arcsec]
    double chi2;        // χ²
    int n_obs;          // number of observations used
    int iterations;     // DC iterations used
    bool converged;

    /// 1-sigma uncertainty of each element.
    std::array<double, ELEMENT_COUNT> sigma() const {
        std::array<double, ELEMENT_COUNT> s;
        for (int i = 0; i < ELEMENT_COUNT; i++)
            s[i] = std::sqrt(covariance(i, i));
        return s;
    }

    /// Elements with sigmas and fit statistics on standard output.
    void print() const {
        const auto s = sigma();
        const auto values = element_array(elements);
        std::cout << std::fixed;
        std::cout << "=== OrbFit Result ===\n";
        for (int k = 0; k < ELEMENT_COUNT; k++)
            print_row(FIT_ELEMENT_ROWS[k], values[k], s[k]);
        print_statistics();
    }

private:
    static void print_row(const ElementRow& row, double value, double sigma) {
        std::cout << std::setw(FIT_LABEL_WIDTH) << row.name << " = "
                  << std::setprecision(row.precision) << value * row.scale
                  << " ± " << sigma * row.scale << row.unit << "\n";
    }

    void print_statistics() const {
        std::cout << std::setw(FIT_LABEL_WIDTH) << "epoch" << " = JD "
                  << std::setprecision(FIT_EPOCH_PRECISION) << elements.epoch
                  << "\n";
        std::cout << "RMS = " << std::setprecision(FIT_RMS_PRECISION) << rms
                  << " arcsec,  " << "chi2 = " << chi2
                  << ",  nobs = " << n_obs << ",  iter = " << iterations
                  << "\n";
        std::cout << "Converged: " << (converged ? "YES" : "NO") << "\n";
    }
};

}  // namespace orbfit

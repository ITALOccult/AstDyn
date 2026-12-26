/**
 * @file KeplerAnomaly.hpp
 * @brief Conversions between mean, eccentric and true anomaly.
 */
#ifndef ASTDYN_COORDINATES_KEPLER_ANOMALY_HPP
#define ASTDYN_COORDINATES_KEPLER_ANOMALY_HPP

#include <cmath>

#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/KeplerianElementsConstants.hpp"

namespace astdyn::coordinates {

/// Newton correction to the eccentric anomaly @p E of the elliptic equation.
inline double elliptic_newton_correction(double E, double M, double e) {
    const double f = E - e * std::sin(E) - M;
    const double fp = 1.0 - e * std::cos(E);
    return f / fp;
}

/**
 * @brief Anomaly conversions of elliptic orbits (angles in radians).
 */
struct KeplerAnomaly {
    /**
     * @brief Solve Kepler's equation M = E - e sin(E) by Newton iteration.
     */
    static double mean_to_eccentric_anomaly(
        double M, double e, double tolerance = keplerian::KEPLER_TOLERANCE,
        int max_iter = keplerian::KEPLER_MAX_ITERATIONS) {
        double E = M;  // Initial guess
        for (int i = 0; i < max_iter; ++i) {
            const double delta = elliptic_newton_correction(E, M, e);
            E -= delta;
            if (std::abs(delta) < tolerance) break;
        }
        return E;
    }

    /** @brief M = E - e sin(E). */
    static double eccentric_to_mean_anomaly(double E, double e) {
        return E - e * std::sin(E);
    }

    /** @brief True anomaly from the eccentric anomaly. */
    static double eccentric_to_true_anomaly(double E, double e) {
        double sin_nu =
            std::sqrt(1.0 - e * e) * std::sin(E) / (1.0 - e * std::cos(E));
        double cos_nu = (std::cos(E) - e) / (1.0 - e * std::cos(E));
        return std::atan2(sin_nu, cos_nu);
    }

    /** @brief Eccentric anomaly from the true anomaly. */
    static double true_to_eccentric_anomaly(double nu, double e) {
        double cos_E = (e + std::cos(nu)) / (1.0 + e * std::cos(nu));
        double sin_E =
            std::sqrt(1.0 - e * e) * std::sin(nu) / (1.0 + e * std::cos(nu));
        return std::atan2(sin_E, cos_E);
    }

    /** @brief True anomaly from the mean anomaly. */
    static double mean_to_true_anomaly(double M, double e) {
        double E = mean_to_eccentric_anomaly(M, e);
        return eccentric_to_true_anomaly(E, e);
    }

    /** @brief Mean anomaly from the true anomaly. */
    static double true_to_mean_anomaly(double nu, double e) {
        double E = true_to_eccentric_anomaly(nu, e);
        return eccentric_to_mean_anomaly(E, e);
    }

    /** @brief Angle reduced to [0, 2π). */
    static double normalized_angle(double angle) {
        angle = std::fmod(angle, 2.0 * constants::PI);
        if (angle < 0.0) angle += 2.0 * constants::PI;
        return angle;
    }
};

}  // namespace astdyn::coordinates

#endif  // ASTDYN_COORDINATES_KEPLER_ANOMALY_HPP

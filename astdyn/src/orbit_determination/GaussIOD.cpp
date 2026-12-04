/**
 * @file GaussIOD.cpp
 * @brief Implementation of Gauss IOD method
 * @author ITALOccult AstDyn Team
 * @date 2025-11-25
 */

#include "astdyn/orbit_determination/GaussIOD.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/coordinates/KeplerianElements.hpp"
#include "astdyn/coordinates/ReferenceFrame.hpp"
#include "astdyn/time/TimeScale.hpp"
#include <cmath>
#include <iostream>
#include <algorithm>

namespace astdyn::orbit_determination {

using namespace astdyn::constants;
using namespace astdyn::coordinates;

// ============================================================================
// GaussIODResult
// ============================================================================

void GaussIODResult::print_summary() const {
    std::cout << "\n=== Gauss IOD Result ===\n";
    std::cout << "Success: " << (success ? "Yes" : "No") << "\n";
    
    if (!success) {
        std::cout << "Error: " << error_message << "\n";
        return;
    }
    
    std::cout << "Epoch: MJD " << epoch_mjd_tdb << "\n";
    std::cout << "Observations used: #" << obs_index_1 << ", #" << obs_index_2 
              << ", #" << obs_index_3 << "\n";
    std::cout << "Iterations: " << iterations << "\n";
    std::cout << "Slant ranges: " << slant_range_1 << ", " << slant_range_2 
              << ", " << slant_range_3 << " AU\n";
    
    // Display position and velocity
    std::cout << "\nCartesian State:\n";
    std::cout << "  r = [" << state.position[0] << ", " << state.position[1] << ", " << state.position[2] << "] AU\n";
    std::cout << "  v = [" << state.velocity[0] << ", " << state.velocity[1] << ", " << state.velocity[2] << "] AU/day\n";
}

// ============================================================================
// GaussIOD
// ============================================================================

GaussIOD::GaussIOD(const GaussIODSettings& settings)
    : settings_(settings) {}

GaussIODResult GaussIOD::compute(
    const std::vector<observations::OpticalObservation>& observations) {
    
    GaussIODResult result;
    result.success = false;
    
    // Validate input
    if (observations.size() < 3) {
        result.error_message = "At least 3 observations required";
        return result;
    }
    
    // Select three optimal observations
    auto selection = select_observations(observations);
    if (!selection) {
        result.error_message = "Could not select suitable observations";
        return result;
    }
    
    auto [idx1, idx2, idx3] = *selection;
    result.obs_index_1 = idx1;
    result.obs_index_2 = idx2;
    result.obs_index_3 = idx3;
    
    if (settings_.verbose) {
        std::cout << "Selected observations: #" << idx1 << ", #" << idx2 
                  << ", #" << idx3 << "\n";
    }
    
    // Compute orbit from selected observations
    return compute_from_three(
        observations[idx1],
        observations[idx2],
        observations[idx3]);
}

GaussIODResult GaussIOD::compute_from_three(
    const observations::OpticalObservation& obs1,
    const observations::OpticalObservation& obs2,
    const observations::OpticalObservation& obs3) {
    
    GaussIODResult result;
    result.success = false;
    
    // Time intervals (in days)
    double t1 = obs1.mjd_utc;
    double t2 = obs2.mjd_utc;
    double t3 = obs3.mjd_utc;
    
    double tau1 = t1 - t2;  // Negative
    double tau3 = t3 - t2;  // Positive
    double tau = tau3 - tau1;
    
    if (settings_.verbose) {
        std::cout << "Time intervals: tau1=" << tau1 << ", tau3=" << tau3 
                  << ", tau=" << tau << " days\n";
    }
    
    // Convert UTC to TDB (MJD)
    double t1_tdb = time::utc_to_tdb(t1);
    double t2_tdb = time::utc_to_tdb(t2);
    double t3_tdb = time::utc_to_tdb(t3);
    
    result.epoch_mjd_tdb = t2_tdb;
    
    // PlanetaryEphemeris expects Julian Date TDB
    constexpr double MJD_TO_JD = constants::JD2000 - constants::MJD2000;
    double jd1_tdb = t1_tdb + MJD_TO_JD;
    double jd2_tdb = t2_tdb + MJD_TO_JD;
    double jd3_tdb = t3_tdb + MJD_TO_JD;
    
    // Get Earth positions at observation times.
    // PlanetaryEphemeris returns heliocentric positions in J2000 equatorial.
    auto earth1 = ephemeris::PlanetaryEphemeris::getState(
        ephemeris::CelestialBody::EARTH, jd1_tdb);
    auto earth2 = ephemeris::PlanetaryEphemeris::getState(
        ephemeris::CelestialBody::EARTH, jd2_tdb);
    auto earth3 = ephemeris::PlanetaryEphemeris::getState(
        ephemeris::CelestialBody::EARTH, jd3_tdb);
    
    // Work consistently in Ecliptic J2000: transform both Earth positions and
    // the line-of-sight vectors from J2000 equatorial to Ecliptic J2000.
    Matrix3d eq_to_ecl = ReferenceFrame::j2000_to_ecliptic();
    Vector3d R1 = eq_to_ecl * earth1.position();
    Vector3d R2 = eq_to_ecl * earth2.position();
    Vector3d R3 = eq_to_ecl * earth3.position();
    
    Vector3d los1 = eq_to_ecl * compute_line_of_sight(obs1.ra, obs1.dec);
    Vector3d los2 = eq_to_ecl * compute_line_of_sight(obs2.ra, obs2.dec);
    Vector3d los3 = eq_to_ecl * compute_line_of_sight(obs3.ra, obs3.dec);
    
    // Solve for slant ranges
    double rho1, rho2, rho3;
    int iterations;
    
    bool converged = solve_slant_ranges(
        tau1, tau3, los1, los2, los3, R1, R2, R3,
        rho1, rho2, rho3, iterations);
    
    if (!converged) {
        result.error_message = "Slant range solution did not converge after " 
                             + std::to_string(iterations) + " iterations";
        return result;
    }
    
    result.slant_range_1 = rho1;
    result.slant_range_2 = rho2;
    result.slant_range_3 = rho3;
    result.iterations = iterations;
    
    // Compute heliocentric position at middle observation
    Vector3d r2 = R2 + rho2 * los2;
    
    // Estimate velocity using f,g functions
    // First get approximate r1 and r3
    Vector3d r1 = R1 + rho1 * los1;
    Vector3d r3 = R3 + rho3 * los3;
    
    // Compute velocity v2 using f,g series: r1 = f1*r2 + g1*v2, r3 = f3*r2 + g3*v2
    double r2_mag = r2.norm();
    double u2 = GMS / (r2_mag * r2_mag * r2_mag);
    double f1 = 1.0 - 0.5 * u2 * tau1 * tau1;
    double g1 = tau1 - (1.0 / 6.0) * u2 * tau1 * tau1 * tau1;
    double f3 = 1.0 - 0.5 * u2 * tau3 * tau3;
    double g3 = tau3 - (1.0 / 6.0) * u2 * tau3 * tau3 * tau3;
    Vector3d v2 = (f3 * r1 - f1 * r3) / (f3 * g1 - f1 * g3);
    
    // Store result
    result.state.position = r2;
    result.state.velocity = v2;
    result.state.epoch_mjd_tdb = t2_tdb;
    result.success = true;
    
    if (settings_.verbose) {
        std::cout << "Converged in " << iterations << " iterations\n";
        std::cout << "Position: [" << r2[0] << ", " << r2[1] << ", " << r2[2] << "] AU\n";
        std::cout << "Velocity: [" << v2[0] << ", " << v2[1] << ", " << v2[2] << "] AU/day\n";
    }
    
    return result;
}

// ============================================================================
// Private methods
// ============================================================================

std::optional<std::array<int, 3>> GaussIOD::select_observations(
    const std::vector<observations::OpticalObservation>& observations) {
    
    int n = observations.size();
    
    // Strategy: select middle observation and find two others with good separation
    int idx2 = n / 2;  // Middle observation
    
    // Find observation before middle with good separation
    int idx1 = -1;
    for (int i = idx2 - 1; i >= 0; --i) {
        double sep = observations[idx2].mjd_utc - observations[i].mjd_utc;
        if (sep >= settings_.min_separation_days && sep <= settings_.max_separation_days) {
            idx1 = i;
            break;
        }
    }
    
    // Find observation after middle with good separation
    int idx3 = -1;
    for (int i = idx2 + 1; i < n; ++i) {
        double sep = observations[i].mjd_utc - observations[idx2].mjd_utc;
        if (sep >= settings_.min_separation_days && sep <= settings_.max_separation_days) {
            idx3 = i;
            break;
        }
    }
    
    if (idx1 < 0 || idx3 < 0) {
        return std::nullopt;
    }
    
    return std::array<int, 3>{idx1, idx2, idx3};
}

Vector3d GaussIOD::compute_line_of_sight(double ra, double dec) const {
    // Convert RA/Dec to unit vector in equatorial frame
    double cos_dec = std::cos(dec);
    return Vector3d{
        cos_dec * std::cos(ra),
        cos_dec * std::sin(ra),
        std::sin(dec)
    };
}

bool GaussIOD::solve_slant_ranges(
    double tau1, double tau3,
    const Vector3d& los1, const Vector3d& los2, const Vector3d& los3,
    const Vector3d& R1, const Vector3d& R2, const Vector3d& R3,
    double& rho1, double& rho2, double& rho3,
    int& iterations) {

    // Gauss method with 8th-order polynomial (Vallado Alg. 52 / BMW Ch. 5)
    // Note: in Cramer's rule with p2 = los1 x los3, los2 . (los1 x los3) = -D0
    double D0 = los1.dot(los2.cross(los3));
    if (std::abs(D0) < 1e-12) {
        iterations = 0;
        return false;  // Observations are coplanar
    }

    Vector3d p1 = los2.cross(los3);
    Vector3d p2 = los1.cross(los3);
    Vector3d p3 = los1.cross(los2);

    double D11 = R1.dot(p1), D21 = R2.dot(p1), D31 = R3.dot(p1);
    double D12 = R1.dot(p2), D22 = R2.dot(p2), D32 = R3.dot(p2);
    double D13 = R1.dot(p3), D23 = R2.dot(p3), D33 = R3.dot(p3);

    double tau = tau3 - tau1;
    double a1 = tau3 / tau;
    double b1 = a1 * (tau * tau - tau3 * tau3) / 6.0;
    double a3 = -tau1 / tau;
    double b3 = a3 * (tau * tau - tau1 * tau1) / 6.0;

    // From r2 = c1*r1 + c3*r3 with c1 = g3/(f1*g3-f3*g1), c3 = -g1/(f1*g3-f3*g1):
    //   c1*rho1*L1 - rho2*L2 + c3*rho3*L3 = -c1*R1 + R2 - c3*R3
    // Solving by Cramer's rule gives, with rho2 = A + B*u (u = mu/r2^3):
    double A = (-a1 * D12 + D22 - a3 * D32) / D0;
    double B = (-b1 * D12 - b3 * D32) / D0;

    double E = los2.dot(R2);
    double R2_sq = R2.squaredNorm();

    // r2^8 + a_coef*r2^6 + b_coef*r2^3 + c_coef = 0
    double a_coef = -(A * A + 2.0 * A * E + R2_sq);
    double b_coef = -2.0 * GMS * B * (A + E);
    double c_coef = -GMS * GMS * B * B;

    // Solve the 8th-order polynomial for r2 via Newton-Raphson.
    // Start from a main-belt-like heliocentric distance.
    double r2_est = 2.5;  // AU
    for (int k = 0; k < 50; ++k) {
        double r2 = r2_est * r2_est;
        double r3 = r2 * r2_est;
        double r5 = r3 * r2;
        double r6 = r3 * r3;
        double r7 = r6 * r2_est;
        double r8 = r6 * r2;

        double f_val = r8 + a_coef * r6 + b_coef * r3 + c_coef;
        double df_val = 8.0 * r7 + 6.0 * a_coef * r5 + 3.0 * b_coef * r2;
        if (std::abs(df_val) < 1e-14) break;

        double step = f_val / df_val;
        r2_est -= step;
        if (r2_est <= 0.1) r2_est = 0.5;
        if (std::abs(step) < 1e-12) break;
    }

    double u0 = GMS / (r2_est * r2_est * r2_est);
    rho2 = A + B * u0;
    if (rho2 <= 0.0) {
        iterations = 0;
        return false;
    }

    // Refine slant ranges iteratively using the f,g series.
    for (iterations = 1; iterations <= settings_.max_iterations; ++iterations) {
        Vector3d r2_vec = R2 + rho2 * los2;
        double r2_mag = r2_vec.norm();
        if (r2_mag < 0.01) {
            return false;
        }

        double u = GMS / (r2_mag * r2_mag * r2_mag);
        double f1 = 1.0 - 0.5 * u * tau1 * tau1;
        double g1 = tau1 - (1.0 / 6.0) * u * tau1 * tau1 * tau1;
        double f3 = 1.0 - 0.5 * u * tau3 * tau3;
        double g3 = tau3 - (1.0 / 6.0) * u * tau3 * tau3 * tau3;

        double denom = f1 * g3 - f3 * g1;
        if (std::abs(denom) < 1e-14) {
            return false;
        }

        double c1 = g3 / denom;
        double c3 = -g1 / denom;

        double rho1_new = (-c1 * D11 + D21 - c3 * D31) / (c1 * D0);
        double rho2_new = (-c1 * D12 + D22 - c3 * D32) / D0;
        double rho3_new = (-c1 * D13 + D23 - c3 * D33) / (c3 * D0);

        if (rho1_new <= 0.0 || rho2_new <= 0.0 || rho3_new <= 0.0) {
            return false;
        }

        double delta = std::abs(rho2_new - rho2);
        rho1 = rho1_new;
        rho2 = rho2_new;
        rho3 = rho3_new;

        if (delta < settings_.tolerance) {
            return true;
        }
    }

    return false;
}

std::pair<double, double> GaussIOD::compute_f_g_coefficients(
    const Vector3d& r, const Vector3d& v, double dt, double mu) const {
    
    double r_mag = r.norm();
    double v_mag = v.norm();
    double rdotv = r.dot(v);
    
    double alpha = 2.0/r_mag - v_mag*v_mag/mu;  // 1/a
    
    if (alpha > 1e-6) {  // Elliptic
        double E0 = std::acos(1.0 - r_mag * alpha);
        double n = std::sqrt(mu * alpha * alpha * alpha);
        double E = E0 + n * dt;
        
        double f = 1.0 - (mu / r_mag) * (1.0 - std::cos(E - E0));
        double g = dt - (1.0 / n) * (E - E0 - std::sin(E - E0));
        
        return {f, g};
    } else {
        // Parabolic/hyperbolic - use series expansion
        double u = mu / (r_mag * r_mag * r_mag);
        double f = 1.0 - 0.5 * u * dt * dt;
        double g = dt - (1.0/6.0) * u * dt * dt * dt;
        return {f, g};
    }
}

} // namespace astdyn::orbit_determination

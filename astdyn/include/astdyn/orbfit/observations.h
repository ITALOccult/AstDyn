#pragma once
#include "constants.h"
#include "linalg.h"
#include "orbital_elements.h"
#include "element_partials.h"
#include "integrator.h"
#include "astdyn/math/CosSin.hpp"
#include <vector>
#include <string>
#include <cmath>

namespace orbfit {

// ─────────────────────────────────────────────────────────────
//  Astrometric observation (RA/Dec)
// ─────────────────────────────────────────────────────────────
struct Observation {
    double t_obs;      // [JD, UTC approx.]
    double ra;         // right ascension [rad]
    double dec;        // declination     [rad]
    double sigma_ra;   // uncertainty in RA*cos(dec) [rad]
    double sigma_dec;  // uncertainty in Dec          [rad]
    Vec3 obs_pos;      // observer heliocentric position [AU]
    std::string station_code;

    // Convenience: weight = 1/sigma^2
    double w_ra() const { return 1.0 / (sigma_ra * sigma_ra); }
    double w_dec() const { return 1.0 / (sigma_dec * sigma_dec); }
};

// ─────────────────────────────────────────────────────────────
//  Observation model: given state vector, compute predicted
//  (RA, Dec) with light-time correction
// ─────────────────────────────────────────────────────────────
struct PredictedObs {
    double ra, dec;  // [rad]
    Vec3 rho;        // topocentric vector (target - obs) [AU]
    double delta;    // distance [AU]
    double lt;       // light-travel time [day]
};

/// Rotates an ecliptic J2000 vector to the equator.
inline Vec3 ecliptic_to_equatorial(const Vec3& v) {
    const auto [ce, se] = astdyn::math::cos_sin(OBLIQUITY_DEG * DEG2RAD);
    return Vec3(v.x, ce * v.y - se * v.z, se * v.y + ce * v.z);
}

/// Equatorial RA [0, 2pi) and Dec of the ecliptic vector @p rho.
inline std::pair<double, double> ecliptic_to_radec(const Vec3& rho) {
    const Vec3 equatorial = ecliptic_to_equatorial(rho);
    double ra = std::atan2(equatorial.y, equatorial.x);
    if (ra < 0) ra += 2.0 * M_PI;
    double dec = std::asin(equatorial.z / equatorial.norm());
    return {ra, dec};
}

// Compute predicted RA/Dec with iterative light-time correction
// sv: state at some epoch; obs: observation record
// integrator propagates sv to t_obs - lt
inline PredictedObs predict(
    const OrbitalElements& el, const Observation& obs,
    const IntegratorOptions& iopt = IntegratorOptions{}) {
    // First approximation: no light-time
    Vec3 rho;
    double lt = 0.0;
    // Iterate (2 iterations usually sufficient)
    for (int iter = 0; iter <= LIGHT_TIME_ITERATIONS; iter++) {
        rho = propagate(elements_to_state(el, el.epoch), obs.t_obs - lt, iopt)
                  .pos -
              obs.obs_pos;
        lt = rho.norm() / CLIGHT;
    }
    const auto radec = ecliptic_to_radec(rho);
    return {radec.first, radec.second, rho, rho.norm(), lt};
}

// ─────────────────────────────────────────────────────────────
//  Residuals for one observation  (O-C)
//  Returns [dRA*cos(Dec), dDec] in arcsec
// ─────────────────────────────────────────────────────────────
inline std::pair<double, double> residual(
    const OrbitalElements& el, const Observation& obs,
    const IntegratorOptions& iopt = IntegratorOptions{}) {
    auto pred = predict(el, obs, iopt);
    // Use computed (predicted) declination for the RA*cos(dec) projection so
    // that residuals and their partials share the same reference frame. This
    // matches the convention in astdyn::orbit_determination::Residuals.
    double dra = (obs.ra - pred.ra) * std::cos(pred.dec);
    double ddec = obs.dec - pred.dec;

    // Wrap dra to [-pi, pi]
    if (dra > M_PI) dra -= 2 * M_PI;
    if (dra < -M_PI) dra += 2 * M_PI;

    return {dra * RAD2ARCSEC, ddec * RAD2ARCSEC};
}

/// Predictions of the orbits moved up and down along one element.
struct PredictionPair {
    PredictedObs plus;
    PredictedObs minus;
    double width = 0.0;  ///< difference of the element between the two
};

/// Predictions of @p obs with element @p j of @p el moved up and down.
inline PredictionPair perturbed_predictions(const OrbitalElements& el,
                                            const Observation& obs,
                                            const IntegratorOptions& iopt,
                                            int j) {
    const ElementPerturbation d = perturb_element(element_array(el), j);
    return {predict(with_elements(d.plus, el), obs, iopt),
            predict(with_elements(d.minus, el), obs, iopt), d.width};
}

// ─────────────────────────────────────────────────────────────
//  Partials ∂(RA*cos(Dec), Dec)/∂(a,e,i,Ω,ω,M0)
//  via numerical differentiation of predict()
// ─────────────────────────────────────────────────────────────
inline Matrix obs_partials(
    const OrbitalElements& el, const Observation& obs,
    const IntegratorOptions& iopt = IntegratorOptions{}) {
    Matrix H(2, ELEMENT_COUNT);
    // Use predicted (computed) declination as projection reference — consistent
    // with residual().
    double cosd = std::cos(predict(el, obs, iopt).dec);

    for (int j = 0; j < ELEMENT_COUNT; j++) {
        const auto pair = perturbed_predictions(el, obs, iopt, j);
        H(0, j) = (pair.plus.ra * cosd - pair.minus.ra * cosd) / pair.width *
                  RAD2ARCSEC;
        H(1, j) = (pair.plus.dec - pair.minus.dec) / pair.width * RAD2ARCSEC;
    }
    return H;
}

// ─────────────────────────────────────────────────────────────
//  Compute RMS of residuals  [arcsec]
// ─────────────────────────────────────────────────────────────
inline double compute_rms(const OrbitalElements& el,
                          const std::vector<Observation>& obs,
                          const IntegratorOptions& iopt = IntegratorOptions{}) {
    double sum = 0.0;
    int n = 0;
    for (auto& o : obs) {
        const auto r = residual(el, o, iopt);
        sum += r.first * r.first + r.second * r.second;
        n += 2;
    }
    return std::sqrt(sum / n);
}

}  // namespace orbfit

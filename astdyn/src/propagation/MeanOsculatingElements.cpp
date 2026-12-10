/**
 * @file MeanOsculatingElements.cpp
 * @brief Mean <-> osculating Keplerian elements: J2 short-period terms and
 *        planetary periodic corrections for the main belt.
 */

#include <cmath>

#include "OrbitalElementsConstants.hpp"
#include "WrappedAngle.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"
#include "astdyn/propagation/PlanetaryPeriodicPerturbations.hpp"

namespace astdyn::propagation {

namespace {

using namespace elements_constants;

/// Quantities shared by the J2 short-period corrections.
struct J2ShortPeriod {
    double k;  ///< J2 (R/a)²
    double e;
    double eta;  ///< sqrt(1 - e²)
    double nu;   ///< true anomaly [rad]
    double sin_i;
    double cos_i;
    double sin2nu;
};

J2ShortPeriod j2_short_period_of(const KeplerianElements& mean, double j2,
                                 double R) {
    J2ShortPeriod t;
    double a = mean.semi_major_axis, e = mean.eccentricity;
    t.k = j2 * (R / a) * (R / a);
    t.e = e;
    t.eta = std::sqrt(1.0 - e * e);
    t.nu = eccentric_to_true_anomaly(
        solve_kepler_equation(mean.mean_anomaly, e), e);
    t.sin_i = std::sin(mean.inclination);
    t.cos_i = std::cos(mean.inclination);
    t.sin2nu = std::sin(2.0 * t.nu);
    return t;
}

double eccentricity_correction(const J2ShortPeriod& t) {
    return (t.k / J2_SHORT_PERIOD_DIVISOR) * t.e * t.eta *
           (1.0 - J2_ECCENTRICITY_COS2_FACTOR * t.cos_i * t.cos_i) * t.sin2nu;
}

double inclination_correction(const J2ShortPeriod& t) {
    return -(t.k / 2.0) * t.e * t.sin_i * t.cos_i * std::cos(2.0 * t.nu);
}

double perihelion_correction(const J2ShortPeriod& t) {
    return (t.k / J2_SHORT_PERIOD_DIVISOR) *
           (J2_PERIHELION_BASE -
            J2_PERIHELION_SIN2_FACTOR * t.sin_i * t.sin_i) *
           (2.0 + t.e * std::cos(t.nu)) * t.sin2nu / t.eta;
}

// NOTE: like v3.1.1, a zero GM is replaced by the Sun's in the caller's
// mean elements too (const_cast).
void apply_planetary_corrections(KeplerianElements& osc,
                                 const KeplerianElements& mean) {
    PlanetaryPeriodicPerturbations mk;
    if (mean.gravitational_parameter < MIN_GRAVITATIONAL_PARAMETER)
        const_cast<KeplerianElements&>(mean).gravitational_parameter =
            constants::GMS;
    auto corr = mk.calculateCorrections(mean, mean.epoch.mjd(), false);
    osc.semi_major_axis += corr[0];
}

bool receives_planetary_corrections(double a_au) {
    return a_au > PLANETARY_CORRECTION_MIN_AU &&
           a_au < PLANETARY_CORRECTION_MAX_AU;
}

void correct_mean_elements(KeplerianElements& mean,
                           const KeplerianElements& target,
                           const KeplerianElements& test) {
    mean.semi_major_axis += (target.semi_major_axis - test.semi_major_axis);
    mean.eccentricity += (target.eccentricity - test.eccentricity);
    mean.inclination += (target.inclination - test.inclination);
    mean.longitude_ascending_node += angle_difference(
        target.longitude_ascending_node, test.longitude_ascending_node);
    mean.argument_perihelion +=
        angle_difference(target.argument_perihelion, test.argument_perihelion);
    mean.mean_anomaly +=
        angle_difference(target.mean_anomaly, test.mean_anomaly);
}

}  // namespace

KeplerianElements mean_to_osculating(const KeplerianElements& mean, double j2,
                                     double R) {
    KeplerianElements osc = mean;
    const J2ShortPeriod t = j2_short_period_of(mean, j2, R);
    osc.eccentricity += eccentricity_correction(t);
    osc.inclination += inclination_correction(t);
    // Guard: eta → 0 for near-parabolic orbits (e → 1); skip the singular
    // correction.
    if (t.eta > MIN_ETA) osc.argument_perihelion += perihelion_correction(t);
    if (receives_planetary_corrections(mean.semi_major_axis))
        apply_planetary_corrections(osc, mean);
    return osc;
}

// Fixed-point iteration: the mean elements whose mean_to_osculating gives
// the requested osculating ones, whatever perturbations that applies.
KeplerianElements osculating_to_mean(const KeplerianElements& osc_elements,
                                     double j2, double central_body_radius) {
    KeplerianElements mean = osc_elements;
    for (int iter = 0; iter < OSCULATING_TO_MEAN_ITERATIONS; ++iter) {
        KeplerianElements osc_test =
            mean_to_osculating(mean, j2, central_body_radius);
        correct_mean_elements(mean, osc_elements, osc_test);
    }
    mean.longitude_ascending_node =
        wrapped_two_pi(mean.longitude_ascending_node);
    mean.argument_perihelion = wrapped_two_pi(mean.argument_perihelion);
    mean.mean_anomaly = wrapped_two_pi(mean.mean_anomaly);
    return mean;
}

}  // namespace astdyn::propagation

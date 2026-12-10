/**
 * @file PlanetaryPeriodicPerturbations.cpp
 * @brief Short-period perturbations of the semi-major axis by the outer
 *        planets (direct part of the Milani-Knezevic series).
 */

#include "astdyn/propagation/PlanetaryPeriodicPerturbations.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

#include "LaplaceCoefficients.hpp"
#include "PlanetaryPerturbationTables.hpp"

namespace astdyn::propagation {
namespace {

using namespace periodic;

/// Asteroid quantities used by every term.
struct AsteroidArguments {
    const KeplerianElements& elements;
    double eccentricity;
    double sin_inclination;
    double mean_motion;
    double mean_longitude;
};

/// Perturbing planet quantities used by every term.
struct PlanetFactors {
    double mean_motion;
    double energy_scale;
    double mean_longitude;
    double eccentricity;
    double sin_inclination;
    double mass_ratio;
};

double normalize(double x) {
    x = std::fmod(x, TWO_PI);
    if (x < 0) x += TWO_PI;
    return x;
}

double power_or_one(double base, int exponent) {
    return (exponent == 0) ? 1.0 : std::pow(base, exponent);
}

AsteroidArguments asteroid_arguments(const KeplerianElements& elements) {
    return {elements, std::max(MIN_ECCENTRICITY, elements.eccentricity),
            std::sin(elements.inclination), elements.mean_motion(),
            normalize(elements.mean_anomaly + elements.argument_perihelion +
                      elements.longitude_ascending_node)};
}

PlanetFactors planet_factors(int planet, double dt) {
    const double a_p = A_PLANET[planet];
    // GMS for AU/day units; GM/a' is the potential per unit mass.
    return {std::sqrt(constants::GMS / (a_p * a_p * a_p)),
            constants::GMS / a_p,
            normalize(FAG_PLANET[planet] + G_PLANET[planet] * dt),
            E_PLANET[planet],
            std::sin(I_PLANET[planet]),
            MASS_PLANET[planet]};
}

double term_amplitude(const AsteroidArguments& asteroid,
                      const PlanetFactors& planet, const DirectHamTerm& term,
                      double leverrier) {
    return (1.0 / (double)term.div) *
           power_or_one(asteroid.eccentricity, term.e_pow) *
           power_or_one(planet.eccentricity, term.ep_pow) *
           power_or_one(asteroid.sin_inclination, term.s_pow) *
           power_or_one(planet.sin_inclination, term.sp_pow) * leverrier *
           planet.mass_ratio * planet.energy_scale;
}

double term_argument(const AsteroidArguments& asteroid,
                     const PlanetFactors& planet, const DirectHamTerm& term) {
    const KeplerianElements& elements = asteroid.elements;
    return term.k_p * planet.mean_longitude +
           term.k_a * asteroid.mean_longitude +
           term.m1 * elements.mean_anomaly +
           term.m2 * elements.argument_perihelion +
           term.m3 * elements.longitude_ascending_node;
}

/// Delta a of one term: 2/(n a) * k_a R_k / divisor * cos(argument); nothing
/// for resonant terms (small divisors) and terms without k_a.
std::optional<double> delta_a_of(const AsteroidArguments& asteroid,
                                 const PlanetFactors& planet,
                                 const DirectHamTerm& term, double leverrier) {
    const double divisor =
        term.k_p * planet.mean_motion + term.k_a * asteroid.mean_motion;
    const double n_a = asteroid.mean_motion * asteroid.elements.semi_major_axis;
    if (std::abs(divisor) < MIN_DIVISOR || term.k_a == 0) return std::nullopt;
    if (std::abs(n_a) < MIN_MEAN_MOTION_TIMES_A) return std::nullopt;
    const double pre_factor = (2.0 / n_a);
    const double resonance_factor =
        (term_amplitude(asteroid, planet, term, leverrier) * term.k_a /
         divisor);
    return pre_factor * resonance_factor *
           std::cos(term_argument(asteroid, planet, term));
}

void add_planet(const AsteroidArguments& asteroid, int planet, double dt,
                double& delta_a) {
    const double alpha = asteroid.elements.semi_major_axis / A_PLANET[planet];
    const PlanetFactors factors = planet_factors(planet, dt);
    const LaplaceCoefficients laplace =
        laplace_coefficients(alpha, MAX_HARMONIC, SERIES_TOLERANCE);
    std::vector<double> cl;
    int last_i_lev = -1;
    for (const auto& term : DIRECT_TERMS) {
        if (term.i_lev != last_i_lev) {
            cl = leverrier_coefficients(term.i_lev, laplace, alpha);
            last_i_lev = term.i_lev;
        }
        const auto term_delta =
            delta_a_of(asteroid, factors, term, cl[term.mul]);
        if (term_delta) delta_a += *term_delta;
    }
}

}  // namespace

PlanetaryPeriodicPerturbations::PlanetaryPeriodicPerturbations() {}

Corrections PlanetaryPeriodicPerturbations::calculateCorrections(
    const KeplerianElements& elements, double mjd) const {
    Corrections corrections{};
    const AsteroidArguments asteroid = asteroid_arguments(elements);
    const double dt = (mjd + MJD_TO_JD) - T0_LONGSTOP;
    double delta_a = 0;
    // Only the outer planets beyond the asteroid perturb it here.
    for (int planet = FIRST_OUTER_PLANET; planet <= LAST_OUTER_PLANET;
         ++planet) {
        if (elements.semi_major_axis < A_PLANET[planet])
            add_planet(asteroid, planet, dt, delta_a);
    }
    corrections[0] = delta_a;
    return corrections;
}

}  // namespace astdyn::propagation

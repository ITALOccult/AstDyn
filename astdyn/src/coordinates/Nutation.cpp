#include "astdyn/coordinates/Nutation.hpp"

#include "NutationCoefficients.hpp"

#include <array>
#include <cmath>

namespace astdyn::coordinates {
namespace {

using namespace nutation;

static_assert(std::size(LUNI_SOLAR_TERMS) == LUNI_SOLAR_TERM_COUNT,
              "IAU 2000A: 678 luni-solar terms");
static_assert(std::size(PLANETARY_TERMS) == PLANETARY_TERM_COUNT,
              "IAU 2000A: 687 planetary terms");

using DelaunayArguments = std::array<double, std::size(MHB_PLANETARY_DELAUNAY)>;

double polynomial_arcsec_to_rad(double t, const ArcsecPolynomial& p) {
    return std::fmod(p.c0 + t * (p.c1 + t * (p.c2 + t * (p.c3 + t * p.c4))),
                     ARCSEC_PER_TURN) *
           ARCSEC_TO_RAD;
}

double linear_rad(double t, const LinearAngle& angle) {
    return std::fmod(angle.c0_rad + angle.rate_rad * t, TWO_PI);
}

double general_precession(double t) {
    return (GENERAL_PRECESSION.c0_rad + GENERAL_PRECESSION.rate_rad * t) * t;
}

/// Mean longitudes of the inner planets [rad].
struct InnerPlanetLongitudes {
    double mercury, venus, earth, mars;
};

/// Mean longitudes of the planets [rad].
struct PlanetLongitudes : InnerPlanetLongitudes {
    double jupiter, saturn, uranus, neptune;
};

PlanetLongitudes planet_longitudes(double t) {
    return {{linear_rad(t, MERCURY_LONGITUDE), linear_rad(t, VENUS_LONGITUDE),
             linear_rad(t, EARTH_LONGITUDE), linear_rad(t, MARS_LONGITUDE)},
            linear_rad(t, JUPITER_LONGITUDE),
            linear_rad(t, SATURN_LONGITUDE),
            linear_rad(t, URANUS_LONGITUDE),
            linear_rad(t, NEPTUNE_LONGITUDE)};
}

/// Fundamental arguments of the luni-solar series [rad].
struct LuniSolarArguments {
    double l, lp, f, d, om;
};

LuniSolarArguments luni_solar_arguments(double t) {
    return {polynomial_arcsec_to_rad(t, MOON_MEAN_ANOMALY),
            polynomial_arcsec_to_rad(t, MHB_SUN_MEAN_ANOMALY),
            polynomial_arcsec_to_rad(t, MOON_ARGUMENT_OF_LATITUDE),
            polynomial_arcsec_to_rad(t, MHB_MOON_ELONGATION),
            polynomial_arcsec_to_rad(t, MOON_NODE)};
}

NutationAngles luni_solar_nutation(double t) {
    const LuniSolarArguments a = luni_solar_arguments(t);
    double dpsi = 0.0, deps = 0.0;
    for (auto it = std::rbegin(LUNI_SOLAR_TERMS);
         it != std::rend(LUNI_SOLAR_TERMS); ++it) {
        const double arg =
            std::fmod(it->nl * a.l + it->nlp * a.lp + it->nf * a.f +
                          it->nd * a.d + it->nom * a.om,
                      TWO_PI);
        dpsi += (it->sp + it->spt * t) * std::sin(arg) + it->cp * std::cos(arg);
        deps += (it->ce + it->cet * t) * std::cos(arg) + it->se * std::sin(arg);
    }
    return {dpsi * TENTH_MICROARCSEC_TO_RAD, deps * TENTH_MICROARCSEC_TO_RAD};
}

/// Planetary longitudes with the general precession pA.
struct PlanetaryArguments {
    PlanetLongitudes planets;
    double precession;
};

double planetary_argument(const PlanetaryTerm& term,
                          const DelaunayArguments& moon,
                          const PlanetaryArguments& arguments) {
    const PlanetLongitudes& p = arguments.planets;
    return std::fmod(term.nl * moon[0] + term.nf * moon[1] + term.nd * moon[2] +
                         term.nom * moon.back() + term.nme * p.mercury +
                         term.nve * p.venus + term.nea * p.earth +
                         term.nma * p.mars + term.nju * p.jupiter +
                         term.nsa * p.saturn + term.nur * p.uranus +
                         term.nne * p.neptune + term.npa * arguments.precession,
                     TWO_PI);
}

DelaunayArguments planetary_delaunay(double t) {
    DelaunayArguments moon{};
    for (std::size_t k = 0; k < moon.size(); ++k)
        moon[k] = linear_rad(t, MHB_PLANETARY_DELAUNAY[k]);
    return moon;
}

NutationAngles planetary_nutation(double t) {
    const DelaunayArguments moon = planetary_delaunay(t);
    const PlanetaryArguments arguments{planet_longitudes(t),
                                       general_precession(t)};
    double dpsi = 0.0, deps = 0.0;
    for (auto it = std::rbegin(PLANETARY_TERMS);
         it != std::rend(PLANETARY_TERMS); ++it) {
        const double arg = planetary_argument(*it, moon, arguments);
        dpsi += it->sp * std::sin(arg) + it->cp * std::cos(arg);
        deps += it->se * std::sin(arg) + it->ce * std::cos(arg);
    }
    return {dpsi * TENTH_MICROARCSEC_TO_RAD, deps * TENTH_MICROARCSEC_TO_RAD};
}

double cio_series(std::span<const CioTerm> terms,
                  const std::array<double, CIO_ARGUMENTS>& arguments) {
    double sum = 0.0;
    for (std::size_t i = terms.size(); i-- > 0;) {
        double a = 0.0;
        for (std::size_t j = 0; j < CIO_ARGUMENTS; ++j)
            a += terms[i].nfa[j] * arguments[j];
        sum += terms[i].s * std::sin(a) + terms[i].c * std::cos(a);
    }
    return sum;
}

/// Arguments of the CIO locator series [rad].
static std::array<double, CIO_ARGUMENTS> cio_arguments(double t) {
    const PlanetLongitudes planets = planet_longitudes(t);
    return {polynomial_arcsec_to_rad(t, MOON_MEAN_ANOMALY),
            polynomial_arcsec_to_rad(t, SUN_MEAN_ANOMALY),
            polynomial_arcsec_to_rad(t, MOON_ARGUMENT_OF_LATITUDE),
            polynomial_arcsec_to_rad(t, MOON_ELONGATION),
            polynomial_arcsec_to_rad(t, MOON_NODE),
            planets.venus,
            planets.earth,
            general_precession(t)};
}

}  // namespace

NutationAngles nutation_iau2000a(double t_centuries) {
    const NutationAngles luni_solar = luni_solar_nutation(t_centuries);
    const NutationAngles planetary = planetary_nutation(t_centuries);
    return {luni_solar.longitude_rad + planetary.longitude_rad,
            luni_solar.obliquity_rad + planetary.obliquity_rad};
}

NutationAngles nutation_iau2006a(double t_centuries) {
    const double j2_factor = IAU2006_J2_RATE * t_centuries;
    const NutationAngles n = nutation_iau2000a(t_centuries);
    return {n.longitude_rad * (1.0 + IAU2006_LONGITUDE_FACTOR + j2_factor),
            n.obliquity_rad * (1.0 + j2_factor)};
}

double cio_locator_rad(double t_centuries, double x_rad, double y_rad) {
    const auto arguments = cio_arguments(t_centuries);
    // Horner from the highest power, whose coefficient has no series.
    double s_arcsec = CIO_POLYNOMIAL_ARCSEC[std::size(CIO_TERMS_BY_ORDER)];
    for (std::size_t k = std::size(CIO_TERMS_BY_ORDER); k-- > 0;)
        s_arcsec = (CIO_POLYNOMIAL_ARCSEC[k] +
                    cio_series(CIO_TERMS_BY_ORDER[k], arguments)) +
                   s_arcsec * t_centuries;
    return s_arcsec * ARCSEC_TO_RAD - x_rad * y_rad / 2.0;
}

double tio_locator_rad(double t_centuries) {
    return TIO_RATE_ARCSEC_PER_CENTURY * t_centuries * ARCSEC_TO_RAD;
}

}  // namespace astdyn::coordinates

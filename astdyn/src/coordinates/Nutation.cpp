#include "astdyn/coordinates/Nutation.hpp"
#include <array>
#include <cmath>

namespace astdyn::coordinates {
namespace {

struct LuniSolarTerm {
    int nl, nlp, nf, nd, nom;
    double sp, spt, cp, ce, cet, se;
};
struct PlanetaryTerm {
    int nl, nf, nd, nom, nme, nve, nea, nma, nju, nsa, nur, nne, npa;
    int sp, cp, se, ce;
};
struct CioTerm {
    int nfa[8];
    double s, c;
};

#include "iau2000a_tables.inc"

static_assert(std::size(LUNI_SOLAR_TERMS) == 678,
              "IAU 2000A: 678 luni-solar terms");
static_assert(std::size(PLANETARY_TERMS) == 687,
              "IAU 2000A: 687 planetary terms");

constexpr double ARCSEC_TO_RAD = 4.848136811095359935899141e-6;
constexpr double TWO_PI = 6.283185307179586476925287;
constexpr double ARCSEC_PER_TURN = 1296000.0;
constexpr double TENTH_MICROARCSEC_TO_RAD = ARCSEC_TO_RAD / 1e7;

double polynomial_arcsec_to_rad(double t, double c0, double c1, double c2,
                                double c3, double c4) {
    return std::fmod(c0 + t * (c1 + t * (c2 + t * (c3 + t * c4))),
                     ARCSEC_PER_TURN) *
           ARCSEC_TO_RAD;
}

double linear_rad(double t, double c0, double c1) {
    return std::fmod(c0 + c1 * t, TWO_PI);
}

// Fundamental arguments, IERS Conventions 2003 (ERFA eraFa*03).
double moon_mean_anomaly(double t) {
    return polynomial_arcsec_to_rad(t, 485868.249036, 1717915923.2178, 31.8792,
                                    0.051635, -0.00024470);
}
double sun_mean_anomaly(double t) {
    return polynomial_arcsec_to_rad(t, 1287104.793048, 129596581.0481, -0.5532,
                                    0.000136, -0.00001149);
}
double moon_argument_of_latitude(double t) {
    return polynomial_arcsec_to_rad(t, 335779.526232, 1739527262.8478, -12.7512,
                                    -0.001037, 0.00000417);
}
double moon_elongation(double t) {
    return polynomial_arcsec_to_rad(t, 1072260.703692, 1602961601.2090, -6.3706,
                                    0.006593, -0.00003169);
}
double moon_node(double t) {
    return polynomial_arcsec_to_rad(t, 450160.398036, -6962890.5431, 7.4722,
                                    0.007702, -0.00005939);
}
double general_precession(double t) {
    return (0.024381750 + 0.00000538691 * t) * t;
}

struct PlanetLongitudes {
    double mercury, venus, earth, mars, jupiter, saturn, uranus, neptune;
};

PlanetLongitudes planet_longitudes(double t) {
    return {linear_rad(t, 4.402608842, 2608.7903141574),
            linear_rad(t, 3.176146697, 1021.3285546211),
            linear_rad(t, 1.753470314, 628.3075849991),
            linear_rad(t, 6.203480913, 334.0612426700),
            linear_rad(t, 0.599546497, 52.9690962641),
            linear_rad(t, 0.874016757, 21.3299104960),
            linear_rad(t, 5.481293872, 7.4781598567),
            linear_rad(t, 5.321159000, 3.8127774000)};
}

NutationAngles luni_solar_nutation(double t) {
    // MHB2000 uses its own expressions for l' and D here (ERFA eraNut00a).
    const double l = moon_mean_anomaly(t), f = moon_argument_of_latitude(t),
                 om = moon_node(t);
    const double lp = polynomial_arcsec_to_rad(t, 1287104.79305, 129596581.0481,
                                               -0.5532, 0.000136, -0.00001149);
    const double d = polynomial_arcsec_to_rad(t, 1072260.70369, 1602961601.2090,
                                              -6.3706, 0.006593, -0.00003169);
    double dpsi = 0.0, deps = 0.0;
    for (auto it = std::rbegin(LUNI_SOLAR_TERMS);
         it != std::rend(LUNI_SOLAR_TERMS); ++it) {
        const double arg = std::fmod(
            it->nl * l + it->nlp * lp + it->nf * f + it->nd * d + it->nom * om,
            TWO_PI);
        dpsi += (it->sp + it->spt * t) * std::sin(arg) + it->cp * std::cos(arg);
        deps += (it->ce + it->cet * t) * std::cos(arg) + it->se * std::sin(arg);
    }
    return {dpsi * TENTH_MICROARCSEC_TO_RAD, deps * TENTH_MICROARCSEC_TO_RAD};
}

double planetary_argument(const PlanetaryTerm& term,
                          const std::array<double, 4>& moon,
                          const PlanetLongitudes& p, double pa) {
    return std::fmod(term.nl * moon[0] + term.nf * moon[1] + term.nd * moon[2] +
                         term.nom * moon[3] + term.nme * p.mercury +
                         term.nve * p.venus + term.nea * p.earth +
                         term.nma * p.mars + term.nju * p.jupiter +
                         term.nsa * p.saturn + term.nur * p.uranus +
                         term.nne * p.neptune + term.npa * pa,
                     TWO_PI);
}

NutationAngles planetary_nutation(double t) {
    // MHB2000 Delaunay arguments for the planetary series (ERFA eraNut00a).
    const std::array<double, 4> moon = {
        linear_rad(t, 2.35555598, 8328.6914269554),
        linear_rad(t, 1.627905234, 8433.466158131),
        linear_rad(t, 5.198466741, 7771.3771468121),
        linear_rad(t, 2.18243920, -33.757045)};
    const PlanetLongitudes planets = planet_longitudes(t);
    const double pa = general_precession(t);
    double dpsi = 0.0, deps = 0.0;
    for (auto it = std::rbegin(PLANETARY_TERMS);
         it != std::rend(PLANETARY_TERMS); ++it) {
        const double arg = planetary_argument(*it, moon, planets, pa);
        dpsi += it->sp * std::sin(arg) + it->cp * std::cos(arg);
        deps += it->se * std::sin(arg) + it->ce * std::cos(arg);
    }
    return {dpsi * TENTH_MICROARCSEC_TO_RAD, deps * TENTH_MICROARCSEC_TO_RAD};
}

template <std::size_t N>
double cio_series(const CioTerm (&terms)[N],
                  const std::array<double, 8>& arguments) {
    double sum = 0.0;
    for (std::size_t i = N; i-- > 0;) {
        double a = 0.0;
        for (std::size_t j = 0; j < 8; ++j) a += terms[i].nfa[j] * arguments[j];
        sum += terms[i].s * std::sin(a) + terms[i].c * std::cos(a);
    }
    return sum;
}

}  // namespace

NutationAngles nutation_iau2000a(double t_centuries) {
    const NutationAngles luni_solar = luni_solar_nutation(t_centuries);
    const NutationAngles planetary = planetary_nutation(t_centuries);
    return {luni_solar.longitude_rad + planetary.longitude_rad,
            luni_solar.obliquity_rad + planetary.obliquity_rad};
}

NutationAngles nutation_iau2006a(double t_centuries) {
    // IAU 2006 adjustments to IAU 2000A (ERFA eraNut06a): J2 secular rate and
    // obliquity.
    const double j2_factor = -2.7774e-6 * t_centuries;
    const NutationAngles n = nutation_iau2000a(t_centuries);
    return {n.longitude_rad * (1.0 + 0.4697e-6 + j2_factor),
            n.obliquity_rad * (1.0 + j2_factor)};
}

double cio_locator_rad(double t_centuries, double x_rad, double y_rad) {
    const double t = t_centuries;
    const PlanetLongitudes planets = planet_longitudes(t);
    const std::array<double, 8> arguments = {moon_mean_anomaly(t),
                                             sun_mean_anomaly(t),
                                             moon_argument_of_latitude(t),
                                             moon_elongation(t),
                                             moon_node(t),
                                             planets.venus,
                                             planets.earth,
                                             general_precession(t)};
    const auto& p = CIO_POLYNOMIAL_ARCSEC;
    const double w0 = p[0] + cio_series(CIO_TERMS_ORDER_0, arguments),
                 w1 = p[1] + cio_series(CIO_TERMS_ORDER_1, arguments);
    const double w2 = p[2] + cio_series(CIO_TERMS_ORDER_2, arguments),
                 w3 = p[3] + cio_series(CIO_TERMS_ORDER_3, arguments);
    const double w4 = p[4] + cio_series(CIO_TERMS_ORDER_4, arguments);
    return (w0 + (w1 + (w2 + (w3 + (w4 + p[5] * t) * t) * t) * t) * t) *
               ARCSEC_TO_RAD -
           x_rad * y_rad / 2.0;
}

double tio_locator_rad(double t_centuries) {
    constexpr double TIO_RATE_ARCSEC_PER_CENTURY = -47e-6;
    return TIO_RATE_ARCSEC_PER_CENTURY * t_centuries * ARCSEC_TO_RAD;
}

}  // namespace astdyn::coordinates

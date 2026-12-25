/**
 * @file NutationCoefficients.hpp
 * @brief Coefficients of the IAU 2000A/2006A nutation and of the CIO
 *        locator s (IERS Conventions 2003/2010, as ERFA).
 */
#ifndef ASTDYN_COORDINATES_NUTATION_COEFFICIENTS_HPP
#define ASTDYN_COORDINATES_NUTATION_COEFFICIENTS_HPP

#include <cstddef>
#include <span>

namespace astdyn::coordinates::nutation {

/// Fundamental arguments in a CIO series term (l, l', F, D, Om, Ve, E, pA).
inline constexpr std::size_t CIO_ARGUMENTS = 8;

/// Multipliers of l, l', F, D and Om.
struct LuniSolarMultipliers {
    int nl, nlp, nf, nd, nom;
};

/// Term of the luni-solar nutation.
struct LuniSolarTerm : LuniSolarMultipliers {
    double sp, spt, cp, ce, cet, se;
};

/// Multipliers of l, F, D and Om.
struct PlanetaryMoonMultipliers {
    int nl, nf, nd, nom;
};

/// Multipliers of the longitudes of the inner planets.
struct InnerPlanetMultipliers {
    int nme, nve, nea, nma;
};

/// Multipliers of the longitudes of the outer planets and of the general
/// precession.
struct OuterPlanetMultipliers {
    int nju, nsa, nur, nne, npa;
};

/// Term of the planetary nutation.
struct PlanetaryTerm : PlanetaryMoonMultipliers,
                       InnerPlanetMultipliers,
                       OuterPlanetMultipliers {
    int sp, cp, se, ce;
};

/// Term of a CIO locator series.
struct CioTerm {
    int nfa[CIO_ARGUMENTS];
    double s, c;
};

// The rows are copied from ERFA as they are, without the inner braces.
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wmissing-braces"
#endif
#include "iau2000a_tables.inc"
#ifdef __clang__
#pragma clang diagnostic pop
#endif

inline constexpr std::size_t LUNI_SOLAR_TERM_COUNT = 678;
inline constexpr std::size_t PLANETARY_TERM_COUNT = 687;

/// The CIO series of each power of t, from t^0 to t^4; the polynomial has
/// one more coefficient, for t^5, with no series.
constexpr std::span<const CioTerm> CIO_TERMS_BY_ORDER[] = {
    CIO_TERMS_ORDER_0, CIO_TERMS_ORDER_1, CIO_TERMS_ORDER_2, CIO_TERMS_ORDER_3,
    CIO_TERMS_ORDER_4};

inline constexpr double ARCSEC_TO_RAD = 4.848136811095359935899141e-6;
inline constexpr double TWO_PI = 6.283185307179586476925287;
inline constexpr double ARCSEC_PER_TURN = 1296000.0;
/// The series amplitudes are in units of 0.1 microarcsecond.
inline constexpr double TENTH_MICROARCSEC_TO_RAD = ARCSEC_TO_RAD / 1e7;

/// c0 + c1 t + ... + c4 t^4 [arcsec], t in Julian centuries TT.
struct ArcsecPolynomial {
    double c0, c1, c2, c3, c4;
};

// Fundamental arguments, IERS Conventions 2003 (ERFA eraFa*03).
inline constexpr ArcsecPolynomial MOON_MEAN_ANOMALY{
    485868.249036, 1717915923.2178, 31.8792, 0.051635, -0.00024470};
inline constexpr ArcsecPolynomial SUN_MEAN_ANOMALY{
    1287104.793048, 129596581.0481, -0.5532, 0.000136, -0.00001149};
inline constexpr ArcsecPolynomial MOON_ARGUMENT_OF_LATITUDE{
    335779.526232, 1739527262.8478, -12.7512, -0.001037, 0.00000417};
inline constexpr ArcsecPolynomial MOON_ELONGATION{
    1072260.703692, 1602961601.2090, -6.3706, 0.006593, -0.00003169};
inline constexpr ArcsecPolynomial MOON_NODE{450160.398036, -6962890.5431,
                                            7.4722, 0.007702, -0.00005939};

// MHB2000 uses its own expressions for l' and D (ERFA eraNut00a).
inline constexpr ArcsecPolynomial MHB_SUN_MEAN_ANOMALY{
    1287104.79305, 129596581.0481, -0.5532, 0.000136, -0.00001149};
inline constexpr ArcsecPolynomial MHB_MOON_ELONGATION{
    1072260.70369, 1602961601.2090, -6.3706, 0.006593, -0.00003169};

/// c0 + rate t [rad].
struct LinearAngle {
    double c0_rad, rate_rad;
};

inline constexpr LinearAngle MERCURY_LONGITUDE{4.402608842, 2608.7903141574};
inline constexpr LinearAngle VENUS_LONGITUDE{3.176146697, 1021.3285546211};
inline constexpr LinearAngle EARTH_LONGITUDE{1.753470314, 628.3075849991};
inline constexpr LinearAngle MARS_LONGITUDE{6.203480913, 334.0612426700};
inline constexpr LinearAngle JUPITER_LONGITUDE{0.599546497, 52.9690962641};
inline constexpr LinearAngle SATURN_LONGITUDE{0.874016757, 21.3299104960};
inline constexpr LinearAngle URANUS_LONGITUDE{5.481293872, 7.4781598567};
inline constexpr LinearAngle NEPTUNE_LONGITUDE{5.321159000, 3.8127774000};

/// General accumulated precession in longitude: (c0 + rate t) t [rad].
inline constexpr LinearAngle GENERAL_PRECESSION{0.024381750, 0.00000538691};

/// MHB2000 Delaunay arguments l, F, D, Om of the planetary series.
inline constexpr LinearAngle MHB_PLANETARY_DELAUNAY[] = {
    {2.35555598, 8328.6914269554},
    {1.627905234, 8433.466158131},
    {5.198466741, 7771.3771468121},
    {2.18243920, -33.757045}};

/// IAU 2006 adjustments to IAU 2000A (ERFA eraNut06a): J2 secular rate and
/// the factor on the nutation in longitude.
inline constexpr double IAU2006_J2_RATE = -2.7774e-6;
inline constexpr double IAU2006_LONGITUDE_FACTOR = 0.4697e-6;

/// TIO locator s' rate [arcsec per century].
inline constexpr double TIO_RATE_ARCSEC_PER_CENTURY = -47e-6;

}  // namespace astdyn::coordinates::nutation

#endif  // ASTDYN_COORDINATES_NUTATION_COEFFICIENTS_HPP

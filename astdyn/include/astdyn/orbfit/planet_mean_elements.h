#pragma once
// Keplerian mean elements of the planets at J2000 and their secular rates
// (deg, deg/century), Standish 1992 simplified. Table only, no functions.
#include "constants.h"

namespace orbfit {

/// Size, shape and inclination, with their rates.
struct PlanetShape {
    double a0, adot;    // AU, AU/cy
    double e0, edot;    // -, -/cy
    double i0, idot;    // deg, deg/cy
};

/// Longitudes with their rates.
struct PlanetLongitudeRates {
    double L0, Ldot;    // mean longitude deg, deg/cy
    double lp0, lpdot;  // long. perihelion deg, deg/cy
    double Om0, Omdot;  // long. node deg, deg/cy
};

struct PlanetKep : PlanetShape, PlanetLongitudeRates {
    double gm;
};

static const PlanetKep PLANET_KEP[PLANET_COUNT] = {
    // Mercury
    {{0.38709927, 3.7e-7, 0.20563593, 1.906e-5, 7.00497902, -0.00594749},
     {252.25032350, 149472.67411175, 77.45779628, 0.16047689, 48.33076593,
      -0.12534081},
     GM_MERCURY},
    // Venus
    {{0.72333566, 3.9e-6, 0.00677672, -4.107e-5, 3.39467605, -0.0007889},
     {181.97909950, 58517.81538729, 131.60246718, 0.00268329, 76.67984255,
      -0.27769418},
     GM_VENUS},
    // Earth-Moon barycentre
    {{1.00000261, 1.23e-6, 0.01671123, -4.392e-5, -0.00001531, -0.01294668},
     {100.46457166, 35999.37244981, 102.93768193, 0.32327364, 0.0, 0.0},
     GM_EARTH + GM_MOON},
    // Mars
    {{1.52371034, 1.847e-4, 0.09339410, 7.882e-5, 1.84969142, -0.00813131},
     {-4.55343205, 19140.30268499, -23.94362959, 0.44441088, 49.55953891,
      -0.29257343},
     GM_MARS},
    // Jupiter
    {{5.20288700, -1.1607e-3, 0.04838624, -1.3253e-4, 1.30439695, -0.00183714},
     {34.39644051, 3034.74612775, 14.72847983, 0.21252668, 100.47390909,
      0.20469106},
     GM_JUPITER},
    // Saturn
    {{9.53667594, -1.25060e-2, 0.05386179, -5.0991e-4, 2.48599187, 0.00193609},
     {49.95424423, 1222.49362201, 92.59887831, -0.41897216, 113.66242448,
      -0.28867794},
     GM_SATURN},
    // Uranus
    {{19.18916464, -1.96176e-2, 0.04725744, -4.397e-5, 0.77263783, -0.00242939},
     {313.23810451, 428.48202785, 170.95427630, 0.40805281, 74.01692503,
      0.04240589},
     GM_URANUS},
    // Neptune
    {{30.06992276, 2.62159e-3, 0.00859048, 5.105e-5, 1.77004347, 3.343e-5},
     {-55.12002969, 218.45945325, 44.96476227, -0.32241464, 131.78422574,
      -0.00508664},
     GM_NEPTUNE},
    // Pluto (for completeness, GM tiny)
    {{39.48211675, -3.12250e-3, 0.24882730, 5.1701e-4, 17.14001206, 1.4004e-4},
     {238.92903833, 145.20780515, 224.06891629, -0.04062942, 110.30393684,
      -0.01183482},
     7.35e-9}};

}  // namespace orbfit

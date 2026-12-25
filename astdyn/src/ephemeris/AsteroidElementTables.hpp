#pragma once
/// Osculating elements of the built-in asteroid perturber sets.

#include "astdyn/core/Constants.hpp"

namespace astdyn::ephemeris::perturber_tables {

/// Name, mass, size and shape of the orbit.
struct AsteroidOrbitShape {
    int number;
    const char* name;
    double gm_km3_s2;
    double a_au;
    double eccentricity;
    double inclination_deg;
};

/// One perturber as tabulated: heliocentric ecliptic J2000 elements.
struct AsteroidElementsRecord : AsteroidOrbitShape {
    double arg_perihelion_deg;
    double node_deg;
    double mean_anomaly_deg;
    double epoch_mjd;
    double mean_motion_deg_day;
    int naif_id;
};

/// Epoch of the elements of bodies known only through an SPK.
inline constexpr double SPK_ONLY_EPOCH_MJD = constants::MJD2000;

/// Epoch of the top-30 table.
inline constexpr double DEFAULT_30_EPOCH_MJD = constants::MJD2000;

/// Top 30 massive asteroids (BC405-like set).
inline constexpr AsteroidElementsRecord DEFAULT_30[] = {
    {1, "Ceres", 62.6284, 2.7675, 0.0760, 10.593, 73.597, 80.3932, 113.410,
     DEFAULT_30_EPOCH_MJD, 0.2141, 2000001},
    {2, "Pallas", 13.80, 2.7730, 0.2299, 34.837, 310.049, 173.0962, 78.194,
     DEFAULT_30_EPOCH_MJD, 0.2133, 2000002},
    {3, "Juno", 1.8, 2.668, 0.258, 12.98, 248.1, 170.3, 34.2,
     DEFAULT_30_EPOCH_MJD, 0.224, 2000003},
    {4, "Vesta", 17.8, 2.3615, 0.0887, 7.142, 151.198, 103.8513, 205.546,
     DEFAULT_30_EPOCH_MJD, 0.2716, 2000004},
    {6, "Hebe", 0.8, 2.425, 0.201, 14.75, 239.1, 138.7, 120.5,
     DEFAULT_30_EPOCH_MJD, 0.262, 2000006},
    {7, "Iris", 1.2, 2.385, 0.231, 5.52, 145.23, 259.56, 18.3,
     DEFAULT_30_EPOCH_MJD, 0.267, 2000007},
    {8, "Flora", 0.5, 2.201, 0.156, 5.88, 285.4, 110.9, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.301, 2000008},
    {9, "Metis", 0.1, 2.387, 0.122, 5.58, 5.7, 68.9, 140.2,
     DEFAULT_30_EPOCH_MJD, 0.266, 2000009},
    {10, "Hygiea", 5.78, 3.1393, 0.1146, 3.831, 283.455, 283.2045, 107.590,
     DEFAULT_30_EPOCH_MJD, 0.1794, 2000010},
    {13, "Egeria", 0.5, 2.576, 0.085, 16.54, 80.2, 43.3, 230.1,
     DEFAULT_30_EPOCH_MJD, 0.238, 2000013},
    {15, "Eunomia", 2.1, 2.6439, 0.1866, 11.737, 97.767, 293.2081, 142.405,
     DEFAULT_30_EPOCH_MJD, 0.2262, 2000015},
    {16, "Psyche", 1.8, 2.9216, 0.1339, 3.096, 227.305, 150.2873, 179.942,
     DEFAULT_30_EPOCH_MJD, 0.1990, 2000016},
    {19, "Fortuna", 0.4, 2.442, 0.159, 1.57, 182.1, 211.3, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.259, 2000019},
    {20, "Massalia", 0.4, 2.409, 0.143, 0.71, 256.4, 206.5, 120.1,
     DEFAULT_30_EPOCH_MJD, 0.263, 2000020},
    {24, "Themis", 0.3, 3.129, 0.132, 0.76, 107.8, 35.9, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.180, 2000024},
    {29, "Amphitrite", 0.4, 2.554, 0.073, 6.10, 63.4, 356.5, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.242, 2000029},
    {31, "Euphrosyne", 1.7, 3.1515, 0.2257, 26.307, 61.588, 31.2873, 325.478,
     DEFAULT_30_EPOCH_MJD, 0.1785, 2000031},
    {45, "Eugenia", 0.4, 2.720, 0.082, 6.61, 204.3, 147.9, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.221, 2000045},
    {48, "Doris", 0.2, 3.110, 0.075, 6.55, 250.2, 177.3, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.181, 2000048},
    {52, "Europa", 1.59, 3.0958, 0.1020, 7.460, 343.545, 129.0380, 252.132,
     DEFAULT_30_EPOCH_MJD, 0.1824, 2000052},
    {65, "Cybele", 1.58, 3.4332, 0.1050, 3.562, 155.889, 155.5463, 196.234,
     DEFAULT_30_EPOCH_MJD, 0.1636, 2000065},
    {87, "Sylvia", 1.50, 3.4876, 0.0808, 10.866, 266.315, 73.3430, 271.478,
     DEFAULT_30_EPOCH_MJD, 0.1610, 2000087},
    {88, "Thisbe", 1.3, 2.7671, 0.1641, 5.222, 36.714, 276.0972, 355.489,
     DEFAULT_30_EPOCH_MJD, 0.2141, 2000088},
    {94, "Aurora", 0.2, 3.161, 0.089, 7.97, 10.2, 2.4, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.177, 2000094},
    {107, "Camilla", 1.12, 3.4886, 0.0692, 10.044, 309.785, 173.0458, 120.234,
     DEFAULT_30_EPOCH_MJD, 0.1609, 2000107},
    {121, "Hermione", 0.3, 3.446, 0.135, 7.59, 240.1, 137.9, 15.6,
     DEFAULT_30_EPOCH_MJD, 0.163, 2000121},
    {324, "Bamberga", 0.7, 2.6835, 0.3381, 11.095, 43.678, 327.8394, 155.234,
     DEFAULT_30_EPOCH_MJD, 0.2226, 2000324},
    {451, "Patientia", 0.8, 3.0639, 0.0764, 15.240, 278.789, 96.9873, 234.456,
     DEFAULT_30_EPOCH_MJD, 0.1843, 2000451},
    {511, "Davida", 2.0, 3.1805, 0.1833, 15.942, 107.234, 270.0945, 186.789,
     DEFAULT_30_EPOCH_MJD, 0.1768, 2000511},
    {704, "Interamnia", 2.1, 3.0616, 0.1502, 17.296, 94.789, 280.3456, 145.234,
     DEFAULT_30_EPOCH_MJD, 0.1844, 2000704},
};

// Osculating heliocentric ecliptic J2000 elements, converted from the
// AstDyS-2 equinoctial .eq1 files (https://newton.spacedys.com/~astdys2/
// epoch/numbered/<n/1000>/<n>.eq1, epoch MJD 61200 TDT, downloaded
// 2026-12-05); Pluto = (134340). Positions are two-body from this epoch:
// checked against sb441-n16.bsp they match within 7e-6 AU at the epoch,
// 6e-3 AU after one year and 0.06 AU after four; use an SPK for long arcs.
// The previous table had elements 4-5 AU off already at J2000.
//
// GM: JPL IOM 392R-21-005 (Farnocchia 2021), Table 1, the values used for
// DE441, au^3/d^2 converted to km^3/s^2 with au = 149597870.7 km.
// number = asteroid number, naif_id = SPICE id (Pluto: 999, not in sb441).
inline constexpr double ASTDYS_ELEMENTS_EPOCH_MJD = 61200.0;

/// Pluto first, then the 16 most massive asteroids.
inline constexpr AsteroidElementsRecord ASTDYN_DEFAULT_SET[] = {
    {134340, "Pluto", constants::GM_PLUTO, 39.3386553269, 0.2476515773,
     17.17592350, 113.07082059, 110.33631910, 53.93384581,
     ASTDYS_ELEMENTS_EPOCH_MJD, 0.0039946139, 999},
    {1, "Ceres", 62.628889, 2.7655526074, 0.0796923291, 10.58802874,
     73.29417291, 80.24863949, 274.41935410, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.2143044492, 2000001},
    {2, "Pallas", 13.665878, 2.7695590179, 0.2307001549, 34.93278996,
     310.96992211, 172.88661612, 254.24964199, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.2138396021, 2000002},
    {3, "Juno", 1.920571, 2.6709895331, 0.2556999510, 12.98658940, 247.89504382,
     169.81164783, 262.73226715, ASTDYS_ELEMENTS_EPOCH_MJD, 0.2257853683,
     2000003},
    {4, "Vesta", 17.288233, 2.3613659709, 0.0902037242, 7.14392675,
     151.46856274, 103.70133850, 81.19018945, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.2716183604, 2000004},
    {7, "Iris", 1.139872, 2.3857462704, 0.2302746568, 5.51856945, 145.40719506,
     259.48508477, 115.29168822, ASTDYS_ELEMENTS_EPOCH_MJD, 0.2674654523,
     2000007},
    {10, "Hygiea", 5.625148, 3.1509741119, 0.1067093534, 3.82951410,
     312.42446149, 283.11975618, 252.03428044, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1762125440, 2000010},
    {15, "Eunomia", 2.023021, 2.6419587603, 0.1877707593, 11.76134047,
     98.46114542, 292.88086190, 159.68914874, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.2295170866, 2000015},
    {16, "Psyche", 1.589658, 2.9257204916, 0.1349323564, 3.09874555,
     230.03249505, 149.97553286, 79.76940550, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1969494733, 2000016},
    {31, "Euphrosyne", 1.079371, 3.1618986802, 0.2157957533, 26.30908996,
     62.00909144, 30.78657571, 182.91456305, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1753000944, 2000031},
    {52, "Europa", 2.683036, 3.0941358157, 0.1124830929, 7.48151712,
     342.80402821, 128.57349148, 348.92269796, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1810902276, 2000052},
    {65, "Cybele", 0.938106, 3.4071491136, 0.1278728591, 3.56528015,
     104.22692449, 155.10009803, 303.90320850, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1567174522, 2000065},
    {87, "Sylvia", 2.168232, 3.4909307458, 0.0942418613, 10.84931754,
     267.10152146, 72.94602603, 123.91992474, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1511096585, 2000087},
    {88, "Thisbe", 1.189808, 2.7662237855, 0.1656267371, 5.22621663,
     36.96682581, 276.31955401, 244.36099869, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.2142264578, 2000088},
    {107, "Camilla", 1.443738, 3.4967300640, 0.0672581118, 10.00613554,
     303.01356153, 172.39411038, 3.46632845, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1507338919, 2000107},
    {511, "Davida", 3.894483, 3.1617928612, 0.1893732353, 15.94979957,
     336.52985043, 107.55415524, 70.43603017, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1753088949, 2000511},
    {704, "Interamnia", 2.830410, 3.0568117378, 0.1550592201, 17.31527774,
     94.06155842, 280.16724130, 221.14493712, ASTDYS_ELEMENTS_EPOCH_MJD,
     0.1844170351, 2000704},
};

}  // namespace astdyn::ephemeris::perturber_tables

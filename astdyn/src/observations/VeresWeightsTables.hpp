/**
 * @file VeresWeightsTables.hpp
 * @brief Tables 2-5 of Veres et al. (2017), sigmas in arcsec.
 */
#ifndef ASTDYN_OBSERVATIONS_VERES_WEIGHTS_TABLES_HPP
#define ASTDYN_OBSERVATIONS_VERES_WEIGHTS_TABLES_HPP

namespace astdyn::observations::veres2017 {

/// Dates of the tables (MJD UTC of 0h).
inline constexpr double MJD_1890 = 11368.0;
inline constexpr double MJD_1950 = 33282.0;
inline constexpr double MJD_2003 = 52640.0;
inline constexpr double MJD_2003_SEPTEMBER = 52883.0;
inline constexpr double MJD_2014 = 56658.0;
inline constexpr double ALWAYS_FROM = -1e9;
inline constexpr double ALWAYS_TO = 1e9;
/// Any catalogue.
inline constexpr const char* ANY = "";
/// MPC catalogue letters: Gaia (DR1, DR2, DR3, EDR3, 2016), PPMXL,
/// USNO-B1.0 and B2.0, UCAC-4.
inline constexpr const char* GAIA = "UVWX6";
inline constexpr const char* PPMXL_GAIA = "tUVWX6";
inline constexpr const char* USNO_B = "o";

/// A row: station, catalogues, period [from, to), sigma.
struct StationSigma {
    const char* station;
    const char* catalogs;
    double from_mjd;
    double to_mjd;
    double sigma_arcsec;
};

/// Tables 2 (by epoch), 3 (most active surveys) and 4 (NEO follow-up;
/// the rows of 309 and G83 hold only for one observer's program and are
/// left out).
inline constexpr StationSigma STATION_SIGMAS[] = {
    {"703", ANY, ALWAYS_FROM, MJD_2014, 1.0},
    {"703", ANY, MJD_2014, ALWAYS_TO, 0.8},
    {"691", ANY, ALWAYS_FROM, MJD_2003, 0.6},
    {"691", ANY, MJD_2003, ALWAYS_TO, 0.5},
    {"644", ANY, ALWAYS_FROM, MJD_2003_SEPTEMBER, 0.6},
    {"644", ANY, MJD_2003_SEPTEMBER, ALWAYS_TO, 0.4},
    {"704", ANY, ALWAYS_FROM, ALWAYS_TO, 1.0},
    {"G96", ANY, ALWAYS_FROM, ALWAYS_TO, 0.5},
    {"F51", ANY, ALWAYS_FROM, ALWAYS_TO, 0.2},
    {"G45", ANY, ALWAYS_FROM, ALWAYS_TO, 0.6},
    {"699", ANY, ALWAYS_FROM, ALWAYS_TO, 0.8},
    {"D29", ANY, ALWAYS_FROM, ALWAYS_TO, 0.75},
    {"C51", ANY, ALWAYS_FROM, ALWAYS_TO, 1.0},
    {"E12", ANY, ALWAYS_FROM, ALWAYS_TO, 0.75},
    {"608", ANY, ALWAYS_FROM, ALWAYS_TO, 0.6},
    {"J75", ANY, ALWAYS_FROM, ALWAYS_TO, 1.0},
    {"645", ANY, ALWAYS_FROM, ALWAYS_TO, 0.3},
    {"673", ANY, ALWAYS_FROM, ALWAYS_TO, 0.3},
    {"689", ANY, ALWAYS_FROM, ALWAYS_TO, 0.5},
    {"950", ANY, ALWAYS_FROM, ALWAYS_TO, 0.5},
    {"H01", ANY, ALWAYS_FROM, ALWAYS_TO, 0.3},
    {"J04", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"W84", ANY, ALWAYS_FROM, ALWAYS_TO, 0.5},
    {"Y28", PPMXL_GAIA, ALWAYS_FROM, ALWAYS_TO, 0.3},
    {"568", GAIA, ALWAYS_FROM, ALWAYS_TO, 0.1},
    {"568", "t", ALWAYS_FROM, ALWAYS_TO, 0.2},
    {"568", USNO_B, ALWAYS_FROM, ALWAYS_TO, 0.5},
    {"T09", GAIA, ALWAYS_FROM, ALWAYS_TO, 0.1},
    {"T12", GAIA, ALWAYS_FROM, ALWAYS_TO, 0.1},
    {"T14", GAIA, ALWAYS_FROM, ALWAYS_TO, 0.1},
    {"K92", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"K93", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"Q63", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"Q64", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"V37", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"W85", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"W86", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"W87", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"K91", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"E10", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4},
    {"F65", ANY, ALWAYS_FROM, ALWAYS_TO, 0.4}};

/// Sigmas from this value up mark observations their source gives no
/// weight (999 in the .rwo): they keep it.
inline constexpr double UNUSABLE_SIGMA_ARCSEC = 100.0;

/// Gaia FPR astrometry: Veres 2017 predates it, and its own sigmas and
/// RA/Dec correlations (mas level) are what JPL weights it with.
inline constexpr const char* GAIA_FPR_STATION = "258";

/// The other CCD observations, with and without a star catalogue.
inline constexpr double CCD_WITH_CATALOG_ARCSEC = 1.0;
inline constexpr double CCD_WITHOUT_CATALOG_ARCSEC = 1.5;

/// Table 5: techniques other than CCD (MPC note 2).
struct TechniqueSigma {
    char note;
    double sigma_arcsec;
};
inline constexpr TechniqueSigma TECHNIQUE_SIGMAS[] = {
    {'E', 0.2},  {'H', 0.2}, {'T', 0.5}, {'e', 0.75},
    {'M', 2.0},  {'S', 1.5}, {'n', 1.0}};
/// Photographic (P, A, N or blank) before 1890, to 1950, after.
inline constexpr const char* PHOTOGRAPHIC_NOTES = "PAN ";
inline constexpr double PHOTOGRAPHIC_BEFORE_1890_ARCSEC = 10.0;
inline constexpr double PHOTOGRAPHIC_TO_1950_ARCSEC = 5.0;
inline constexpr double PHOTOGRAPHIC_AFTER_1950_ARCSEC = 2.5;

}  // namespace astdyn::observations::veres2017

#endif  // ASTDYN_OBSERVATIONS_VERES_WEIGHTS_TABLES_HPP

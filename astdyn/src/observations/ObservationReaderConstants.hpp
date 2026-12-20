#pragma once
/// Columns and fixed values of the MPC 80-column and OrbFit .rwo readers.

#include <cstddef>

#include "astdyn/io/MPCFormat.hpp"

namespace astdyn::observations::reader {

using io::mpc80::Column;

/// Sexagesimal right ascension and declination to degrees.
inline constexpr double DEG_PER_HOUR = 15.0;
inline constexpr double DEG_PER_TIME_MINUTE = 0.25;
inline constexpr double DEG_PER_TIME_SECOND = 15.0 / 3600.0;
inline constexpr double ARCMIN_PER_DEG = 60.0;
inline constexpr double ARCSEC_PER_DEG = 3600.0;

/// MPC 80 columns: packed number (1-5) and provisional part (6-12) of the
/// designation, flags, magnitude and band, catalogue.
inline constexpr Column MPC_PACKED_NUMBER{0, 5};
inline constexpr Column MPC_PROVISIONAL{5, 7};
inline constexpr std::size_t MPC_DISCOVERY_COLUMN = 12;
inline constexpr std::size_t MPC_NOTE1_COLUMN = 13;
inline constexpr std::size_t MPC_NOTE2_COLUMN = 14;
inline constexpr Column MPC_MAGNITUDE{65, 5};
inline constexpr std::size_t MPC_BAND_COLUMN = 70;
inline constexpr std::size_t MPC_CATALOG_COLUMN = 71;
/// Uncertainty given to every MPC observation [arcsec].
inline constexpr double MPC_DEFAULT_SIGMA_ARCSEC = 0.5;
/// Blanks written in columns 57-65 and 72-77.
inline constexpr const char* MPC_BLANK_57_65 = "         ";
inline constexpr const char* MPC_BLANK_72_77 = "      ";
inline constexpr const char* MPC_NO_MAGNITUDE = "     ";
inline constexpr int MPC_MAGNITUDE_DIGITS = 1;
/// Written date: year, month and day widths, day digits.
inline constexpr int MPC_YEAR_WIDTH = 4;
inline constexpr int MPC_MONTH_WIDTH = 2;
inline constexpr int MPC_DAY_WIDTH = 8;
inline constexpr int MPC_DAY_DIGITS = 5;

/// Packed numbers: 00001-99999, A0000-z9999 (100000-619999, the letter is a
/// base-62 digit) and ~0000-~zzzz (from 620000, four base-62 digits).
inline constexpr std::size_t PACKED_NUMBER_LENGTH = 5;
inline constexpr int NUMBERS_PER_LETTER = 10000;
inline constexpr char TILDE_NUMBER_MARK = '~';
inline constexpr int FIRST_TILDE_NUMBER = 620000;
inline constexpr int BASE_62 = 62;
inline constexpr int DECIMAL_DIGITS = 10;
inline constexpr int LETTERS = 26;
/// Comets: number in columns 1-4, orbit type in column 5.
inline constexpr std::size_t COMET_TYPE_COLUMN = 4;
inline constexpr const char* COMET_TYPES = "CPDXAI";
/// Packed provisional designation "K07Tf8A": century, year, half month,
/// order (base-62 tens and units), second letter (or comet fragment).
inline constexpr std::size_t PACKED_PROVISIONAL_LENGTH = 7;
inline constexpr std::size_t PACKED_HALF_MONTH = 3;
inline constexpr std::size_t PACKED_ORDER_TENS = 4;
inline constexpr std::size_t PACKED_ORDER_UNITS = 5;
inline constexpr std::size_t PACKED_LAST = 6;
inline constexpr char WHOLE_COMET = '0';
/// Survey designations: "PLS2040" is 2040 P-L.
struct SurveyCode {
    const char* packed;
    const char* name;
};
inline constexpr SurveyCode SURVEY_CODES[] = {
    {"PLS", "P-L"}, {"T1S", "T-1"}, {"T2S", "T-2"}, {"T3S", "T-3"}};
inline constexpr std::size_t SURVEY_CODE_LENGTH = 3;

/// Note 2 of observations made of two records: the second one, with the
/// observer's place, has the same letter in lower case.
inline constexpr const char* MPC_SATELLITE_NOTES = "ST";
inline constexpr const char* MPC_ROVING_NOTES = "VW";
inline constexpr const char* MPC_SECOND_RECORD_NOTES = "stvwrq";
/// Replaced discovery observations (X, x: the MPC keeps them for the record
/// only) and radar (R, Q) are not optical observations to fit.
inline constexpr const char* MPC_IGNORED_NOTES = "XxRQ";
/// 'T' alone is a transit circle; followed by 't' it is a satellite.
inline constexpr char MPC_TRANSIT_NOTE = 'T';
/// Second record: unit flag (1 = km, 2 = AU), then X, Y, Z of a satellite,
/// or longitude, latitude [deg] and altitude [m] of a roving observer.
inline constexpr std::size_t MPC_SPACE_UNIT_COLUMN = 32;
inline constexpr Column MPC_SPACE_X{34, 11};
inline constexpr Column MPC_SPACE_Y{46, 11};
inline constexpr Column MPC_SPACE_Z{58, 11};
inline constexpr Column MPC_ROVING_SITE{33, 28};
/// Unit flag of both formats, and the kilometre.
inline constexpr char SPACE_UNIT_AU = '2';
inline constexpr double M_PER_KM = 1000.0;

/// OrbFit .rwo records (Fortran FORMAT 110, 120, 521).
inline constexpr std::size_t RWO_MIN_RECORD_LENGTH = 150;
inline constexpr std::size_t RWO_TYPE_COLUMN = 11;
/// From version 3 of the .rwo (OrbFit 5, ESA NEOCC) the designation is
/// three columns wider; every later column moves by as much.
inline constexpr int RWO_WIDE_DESIGNATION_VERSION = 3;
inline constexpr std::size_t RWO_DESIGNATION_EXTRA = 3;
inline constexpr std::size_t RWO_SATELLITE_FLAG_COLUMN = 13;
inline constexpr Column RWO_DESIGNATION{1, 9};
inline constexpr Column RWO_DATE{17, 21};
inline constexpr Column RWO_RA{50, 12};
inline constexpr Column RWO_DEC{103, 13};
inline constexpr Column RWO_RA_RMS{73, 9};
inline constexpr Column RWO_DEC_RMS{126, 9};
/// RMS at or below this [arcsec] is not a usable sigma; 999 (AstDyS's
/// weight ~0) is kept as it is.
inline constexpr double RWO_MIN_RMS_ARCSEC = 0.001;
inline constexpr double RWO_DEFAULT_SIGMA_ARCSEC = 1.0;

/// FCCT14 bias columns: RA and Dec field groups, width, bias token.
inline constexpr std::size_t RWO_RA_FIELDS = 50;
inline constexpr std::size_t RWO_DEC_FIELDS = 103;
inline constexpr std::size_t RWO_FIELDS_WIDTH = 53;
inline constexpr std::size_t RWO_BIAS_TOKEN = 6;
/// cos(Dec) floor of the RA bias near the poles.
inline constexpr double RWO_MIN_COS_DEC = 1e-6;

/// MPC letter of the star catalogue ("Cat").
inline constexpr std::size_t RWO_CATALOG_COLUMN = 178;

/// Observatory code: fixed column, and the backward scan of truncated
/// lines (stops at column 100, needs column 102, looks 20 back).
inline constexpr Column RWO_OBSERVATORY{180, 3};
inline constexpr std::size_t RWO_SCAN_STOP_COLUMN = 100;
inline constexpr std::size_t RWO_SCAN_MIN_COLUMN = 102;
inline constexpr std::size_t RWO_SCAN_BACK = 20;
inline constexpr const char* GEOCENTRE_CODE = "500";

/// "Val" magnitude field, and the plausible range.
inline constexpr Column RWO_MAGNITUDE{156, 4};
inline constexpr double RWO_MAX_MAGNITUDE = 30.0;

/// Satellite position line: unit flag (1 = km, 2 = AU) and coordinates.
inline constexpr std::size_t RWO_SPACE_UNIT_COLUMN = 34;
/// Roving observer line: longitude, latitude [deg], altitude [m].
inline constexpr Column RWO_ROVING_SITE{34, 30};

/// Selection flags "... Chi A M": A is the second-to-last field.
inline constexpr std::size_t RWO_MIN_FLAG_FIELDS = 3;

/// Plausible calendar dates; others are reported.
inline constexpr int MIN_PLAUSIBLE_YEAR = 1000;
inline constexpr int MAX_PLAUSIBLE_YEAR = 3000;
inline constexpr int MONTHS_PER_YEAR = 12;
inline constexpr double MAX_DAY_OF_MONTH = 32;

}  // namespace astdyn::observations::reader

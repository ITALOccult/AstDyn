#pragma once
/// Units, time window and photometric defaults of the Horizons client.

namespace astdyn::io::horizons {

/// Horizons VECTORS are in km and km/s; GM in km^3/s^2.
inline constexpr double M_PER_KM = 1000.0;
inline constexpr double M3_PER_KM3 = 1e9;

/// MJD -> JD of the start and stop of the one-step query window.
inline constexpr double MJD_TO_JD_START = 2400000.5;
inline constexpr double MJD_TO_JD_STOP = 2400000.6;
/// Digits of the JD in the query.
inline constexpr int JULIAN_DATE_DIGITS = 9;

/// Sexagesimal fields of the OBSERVER table.
inline constexpr double MINUTES_PER_UNIT = 60.0;
inline constexpr double SECONDS_PER_UNIT = 3600.0;
inline constexpr double DEG_PER_HOUR = 15.0;

/// Diameter from H when Horizons gives none (Occult4 "Augmented"):
/// D [km] = 1329 / sqrt(pV) * 10^(-H/5), with pV = 0.15 when no albedo is
/// measured.
inline constexpr double PHOTOMETRIC_DIAMETER_KM = 1329.0;
inline constexpr double DEFAULT_ALBEDO = 0.15;
inline constexpr double MAGNITUDE_BASE = 10.0;
inline constexpr double MAGNITUDE_EXPONENT = -0.2;

}  // namespace astdyn::io::horizons

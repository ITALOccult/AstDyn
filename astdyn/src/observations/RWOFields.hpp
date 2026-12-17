#pragma once
/// Fields of an OrbFit .rwo optical record.

#include <optional>
#include <string>

#include "astdyn/io/MPCFormat.hpp"
#include "astdyn/observations/Observation.hpp"

namespace astdyn::observations::rwo_fields {

/// "YYYY MM DD.ddddddddddd" (FORMAT 120); implausible dates are reported.
time::EpochUTC date(const std::string& date_str);

/// RMS of a coordinate [arcsec] in the given columns; 1" when absent.
double sigma_arcsec(const std::string& line, io::mpc80::Column column);

/// Station code: fixed column, else scanned back from the line end, else
/// the geocentre.
std::string observatory(const std::string& line);

/// "Val" magnitude, when present and plausible.
std::optional<double> magnitude(const std::string& line);

/// Astrometry selection flag "A" (true = used in AstDyS's fit).
std::optional<bool> astrometry_selection_flag(const std::string& line);

/// Removes the FCCT14 catalogue bias published in the "Bias" columns.
void subtract_catalog_bias(const std::string& line, OpticalObservation& obs);

/// MPC letter of the star catalogue (' ' when the line has none).
char catalog_letter(const std::string& line);

}  // namespace astdyn::observations::rwo_fields

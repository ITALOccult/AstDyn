#pragma once
/// Packed designations of the MPC 80-column record
/// (https://www.minorplanetcenter.net/iau/info/PackedDes.html).

#include <string>

namespace astdyn::observations::packed {

/// Number of a minor planet from columns 1-5 ("09091", "g0248", "~0qHj");
/// 0 when the text is not one (blank, comet, natural satellite).
int minor_planet_number(const std::string& text);

/// "0067P" -> "67P"; empty when the text is not a numbered comet.
std::string numbered_comet(const std::string& text);

/// "K07Tf8A" -> "2007 TA418", "PLS2040" -> "2040 P-L", "J94P01b" ->
/// "1994 P1-B"; any other text unchanged.
std::string provisional(const std::string& text);

}  // namespace astdyn::observations::packed

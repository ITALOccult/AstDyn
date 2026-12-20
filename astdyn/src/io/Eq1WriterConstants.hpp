#pragma once
/// Layout of the records of an OEF2.0 .eq1 file.

namespace astdyn::io::eq1_writer {

/// Three COV values to a line, as AstDyS does.
inline constexpr int COV_VALUES_PER_LINE = 3;

/// Room for one value written with 17 significant digits.
inline constexpr int VALUE_BUFFER_SIZE = 32;

}  // namespace astdyn::io::eq1_writer

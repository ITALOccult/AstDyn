#pragma once
/// Printed precision, tolerance and help text of astdyn_convert.

namespace astdyn_convert {

/// Digits of the semi-major axis and eccentricity, and of the angles.
inline constexpr int SHAPE_DIGITS = 9;
inline constexpr int ANGLE_DIGITS = 6;
/// Digits of the OSCULATING - MEAN differences of a and e, and of the
/// angles.
inline constexpr int SHAPE_DIFFERENCE_DIGITS = 6;
inline constexpr int ANGLE_DIFFERENCE_DIGITS = 3;
/// a [AU] and e closer than this count as unchanged by the conversion.
inline constexpr double UNCHANGED_ELEMENT_TOLERANCE = 1e-12;

inline constexpr const char* USAGE_TEXT = R"(
AstDyn Configuration Converter
===============================

Usage:
  astdyn_convert --config <path/to/config>
  astdyn_convert --oef <file.oef> --obs <file.obs>
  
Options:
  --config <dir>       Directory with object.oef, object.obs, object.opt
  --object <name>      Object name (default: from filename)
  --oef <file>         Input OEF file
  --obs <file>         Input observation file (.obs or .rwo)
  --output <dir>       Output directory (default: current)
  --convert-mean       Convert MEAN → OSCULATING elements
  --verbose           Print detailed information

Examples:
  # Load complete configuration
  astdyn_convert --config ./data --object ceres
  
  # Convert mean elements
  astdyn_convert --oef ceres_mean.oef --convert-mean --output ./output
  
  # Process observations
  astdyn_convert --oef ceres.oef --obs ceres.rwo --output ./results

)";

}  // namespace astdyn_convert

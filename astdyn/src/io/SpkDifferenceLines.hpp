#pragma once
/// States from SPK type 21 segments (extended modified difference arrays,
/// the format of JPL Horizons small-body SPK files), as SPICE spke21.

#include <astdyn/io/SPKReader.hpp>

#include <istream>

#include "DafFile.hpp"
#include "SpkConstants.hpp"

namespace astdyn::io::spk {

/// State of a type 21 segment at @p et, read from @p file.
StateVector type21_state(std::istream& file, const SPKReader::SPKSegment& seg,
                         double et, daf::ByteOrder order);

}  // namespace astdyn::io::spk

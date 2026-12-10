#pragma once
/// States from SPK type 13 segments (cubic Hermite between two states).

#include <astdyn/io/SPKReader.hpp>
#include <istream>

#include "DafFile.hpp"
#include "SpkConstants.hpp"

namespace astdyn::io::spk {

/// State of a type 13 segment at @p et, read from @p file.
StateVector type13_state(std::istream& file, const SPKReader::SPKSegment& seg,
                         double et, daf::ByteOrder order);

}  // namespace astdyn::io::spk

#pragma once
/// Segment index of an SPK file.

#include <astdyn/io/SPKReader.hpp>
#include <istream>
#include <map>

#include "DafFile.hpp"

namespace astdyn::io::spk {

/// Segments of the file by body, with the type 2 and 21 record layouts.
std::multimap<int, SPKReader::SPKSegment> read_segment_index(
    std::istream& file, daf::ByteOrder order);

}  // namespace astdyn::io::spk

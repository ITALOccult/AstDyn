#pragma once
/// Epoch lists of SPK segments that store records followed by their
/// epochs (types 13 and 21).

#include <astdyn/io/SPKReader.hpp>

#include <istream>
#include <vector>

#include "DafFile.hpp"

namespace astdyn::io::spk {

/// The two trailing numbers of the segment: a type-specific size, then N.
struct EpochTrailer {
    int size;
    int count;
};

/// Records of @p record_size doubles, then their epochs.
struct EpochLayout {
    int record_size;
    int count;
};

/// Trailer of @p seg; throws when N or the size is not positive.
EpochTrailer trailer_of(std::istream& file, const SPKReader::SPKSegment& seg,
                        daf::ByteOrder order);

/// The N epochs stored after the N records.
std::vector<double> epochs_of(std::istream& file,
                              const SPKReader::SPKSegment& seg,
                              EpochLayout layout, daf::ByteOrder order);

/// One record of a segment: its layout and its index (from 0).
struct RecordSlot {
    EpochLayout layout;
    int index;
};

/// The record of @p seg at @p slot.
std::vector<double> record_of(std::istream& file,
                              const SPKReader::SPKSegment& seg,
                              RecordSlot slot, daf::ByteOrder order);

}  // namespace astdyn::io::spk

#include "SpkEpochs.hpp"

#include <stdexcept>
#include <string>

#include "SpkConstants.hpp"

namespace astdyn::io::spk {

EpochTrailer trailer_of(std::istream& file, const SPKReader::SPKSegment& seg,
                        daf::ByteOrder order) {
    std::vector<double> trailer(EPOCH_TRAILER);
    daf::read_doubles(file, seg.end_addr - EPOCH_TRAILER, trailer, order);
    const EpochTrailer result{static_cast<int>(trailer[0]),
                              static_cast<int>(trailer[1])};
    if (result.count <= 0 || result.size <= 0)
        throw std::runtime_error("Invalid SPK segment trailer: " +
                                 std::to_string(trailer[0]) + ", " +
                                 std::to_string(trailer[1]));
    return result;
}

std::vector<double> epochs_of(std::istream& file,
                              const SPKReader::SPKSegment& seg,
                              EpochLayout layout, daf::ByteOrder order) {
    std::vector<double> epochs(layout.count);
    const long long first = static_cast<long long>(seg.start_addr) - 1 +
                            static_cast<long long>(layout.count) *
                                layout.record_size;
    daf::read_doubles(file, first, epochs, order);
    return epochs;
}

std::vector<double> record_of(std::istream& file,
                              const SPKReader::SPKSegment& seg,
                              RecordSlot slot, daf::ByteOrder order) {
    std::vector<double> record(slot.layout.record_size);
    const long long first =
        static_cast<long long>(seg.start_addr) - 1 +
        static_cast<long long>(slot.index) * slot.layout.record_size;
    daf::read_doubles(file, first, record, order);
    return record;
}

}  // namespace astdyn::io::spk

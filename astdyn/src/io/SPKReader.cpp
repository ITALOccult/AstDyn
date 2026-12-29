/**
 * @file SPKReader.cpp
 * @brief Native reader of SPK ephemerides (DAF files), types 2, 13 and 21.
 */

#include "astdyn/io/SPKReader.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

#include "DafFile.hpp"
#include "SpkChebyshev.hpp"
#include "SpkConstants.hpp"
#include "SpkDifferenceLines.hpp"
#include "SpkHermite.hpp"
#include "SpkIndex.hpp"
#include "astdyn/io/PathUtils.hpp"

namespace astdyn::io {
namespace {

using Segment = SPKReader::SPKSegment;
using SegmentRange = std::pair<std::multimap<int, Segment>::const_iterator,
                               std::multimap<int, Segment>::const_iterator>;

std::string no_data_message(int target_id, double et,
                            const SegmentRange& range) {
    std::string message = "No SPK data found for body " +
                          std::to_string(target_id) + " at time " +
                          std::to_string(et);
    if (range.first == range.second)
        return message + ". Body ID not present in file.";
    message += ". Available ranges: ";
    for (auto it = range.first; it != range.second; ++it) {
        message += "[" + std::to_string(it->second.start_et) + " : " +
                   std::to_string(it->second.end_et) + "] ";
    }
    return message;
}

void require_record_in_segment(const Segment& seg, int index, long long first) {
    if (index < 0) {
        throw std::runtime_error("Negative SPK record index: " +
                                 std::to_string(index));
    }
    const long long start = seg.start_addr;
    if (first < start - 1 || first + seg.rsize > seg.end_addr) {
        throw std::runtime_error(
            "SPK address out of segment bounds: addr=" + std::to_string(first) +
            " seg=" + std::to_string(seg.start_addr) + "-" +
            std::to_string(seg.end_addr));
    }
}

/// Offset in doubles (from 0) of a record. long long throughout: no int
/// overflow before the bounds check.
long long record_address(const Segment& seg, int index) {
    return static_cast<long long>(seg.start_addr) +
           static_cast<long long>(index) * seg.rsize - 1;
}

/// Whole records that fit in the segment, by the same bound as
/// require_record_in_segment().
int record_count(const Segment& seg) {
    return (seg.end_addr - seg.start_addr + 1) / seg.rsize;
}

}  // namespace

ReleasableFile::ReleasableFile(const std::string& filename)
    : filename_(expand_home(filename)) {
    opened_file();
}

std::ifstream& ReleasableFile::opened_file() {
    if (file_.is_open()) return file_;
    file_.open(filename_, std::ios::binary);
    if (!file_)
        throw std::runtime_error("Could not open SPK file: " + filename_);
    return file_;
}

void ReleasableFile::reopen_file() {
    std::lock_guard<std::mutex> lock(file_mutex_);
    opened_file();
}

void ReleasableFile::release_file() {
    std::lock_guard<std::mutex> lock(file_mutex_);
    if (file_.is_open()) file_.close();
}

SPKSegmentFile::SPKSegmentFile(const std::string& filename)
    : ReleasableFile(filename) {
    std::ifstream& file = opened_file();
    const daf::ByteOrder order = daf::byte_order_of(file);
    is_swapped_ = order.is_swapped;
    segments_ = spk::read_segment_index(file, order);
}

SPKSegmentFile::~SPKSegmentFile() {
    if (file_.is_open()) file_.close();
}

std::optional<spk::StateVector> SPKReader::findState(int target_id,
                                                     double et) {
    const SegmentRange range = segments_.equal_range(target_id);
    for (auto it = range.first; it != range.second; ++it) {
        if (et >= it->second.start_et && et <= it->second.end_et)
            return state_in(it->second, et);
    }
    return std::nullopt;
}

spk::StateVector SPKReader::getState(int target_id, double et) {
    if (const auto state = findState(target_id, et)) return *state;
    throw std::runtime_error(
        no_data_message(target_id, et, segments_.equal_range(target_id)));
}

int SPKSegmentFile::getCenter(int target_id) const {
    auto it = segments_.find(target_id);
    if (it != segments_.end()) return it->second.center_id;
    return -1;
}

std::vector<int> SPKSegmentFile::getAvailableIDs() const {
    std::unordered_set<int> ids;
    for (const auto& [id, seg] : segments_) ids.insert(id);
    return std::vector<int>(ids.begin(), ids.end());
}

std::vector<SPKReader::SPKSegment> SPKSegmentFile::getSegments() const {
    std::vector<SPKSegment> res;
    for (const auto& [id, seg] : segments_) res.push_back(seg);
    return res;
}

spk::StateVector SPKReader::evaluateType21(const SPKSegment& seg, double et) {
    std::lock_guard<std::mutex> lock(file_mutex_);
    return spk::type21_state(opened_file(), seg, et, {is_swapped_});
}

spk::StateVector SPKReader::state_in(const SPKSegment& seg, double et) {
    switch (seg.type) {
        case spk::TYPE_CHEBYSHEV:
            return evaluateType2(seg, et);
        case spk::TYPE_EXTENDED:
            return evaluateType21(seg, et);
        case spk::TYPE_HERMITE:
            return evaluateType13(seg, et);
        default:
            throw std::runtime_error("Unsupported SPK segment type: " +
                                     std::to_string(seg.type));
    }
}

std::span<const double> SPKSegmentFile::record_at(const SPKSegment& seg,
                                                  double et) {
    const int index =
        static_cast<int>(std::floor((et - seg.init_sec) / seg.intlen));
    Type2Block& block = type2_blocks_[seg.body_id];
    const std::size_t size = seg.rsize;
    const bool is_loaded =
        block.seg == &seg && index >= block.first_index &&
        (index - block.first_index + 1) * size <= block.coeffs.size();
    if (!is_loaded) load_block(seg, index, block);
    return std::span<const double>(block.coeffs)
        .subspan((index - block.first_index) * size, size);
}

void SPKSegmentFile::load_block(const SPKSegment& seg, int index,
                                Type2Block& block) {
    require_record_in_segment(seg, index, record_address(seg, index));
    const int first_index = index - index % spk::TYPE2_BLOCK_RECORDS;
    const int count =
        std::min(spk::TYPE2_BLOCK_RECORDS, record_count(seg) - first_index);
    block.seg = nullptr;  // not valid if the reading throws
    block.first_index = first_index;
    block.coeffs.resize(static_cast<std::size_t>(count) * seg.rsize);
    daf::read_doubles(opened_file(), record_address(seg, first_index),
                      block.coeffs, {is_swapped_});
    block.seg = &seg;
}

spk::StateVector SPKReader::evaluateType2(const SPKSegment& seg, double et) {
    std::lock_guard<std::mutex> lock(file_mutex_);
    return spk::type2_state(record_at(seg, et), et);
}

spk::StateVector SPKReader::evaluateType13(const SPKSegment& seg, double et) {
    std::lock_guard<std::mutex> lock(file_mutex_);
    return spk::type13_state(opened_file(), seg, et, {is_swapped_});
}

}  // namespace astdyn::io

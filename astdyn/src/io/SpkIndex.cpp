/**
 * @file SpkIndex.cpp
 * @brief Summary records of an SPK file: its segments.
 */

#include "SpkIndex.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "SpkConstants.hpp"

namespace astdyn::io::spk {
namespace {

using Segment = SPKReader::SPKSegment;

/// What every reader of the index needs.
struct IndexSource {
    std::istream& file;
    daf::ByteOrder order;
};

int first_summary_record(const std::vector<char>& file_record,
                         daf::ByteOrder order) {
    const int fward =
        daf::value_at<int>(file_record.data() + FWARD_OFFSET, order);
    return (fward <= 0) ? DEFAULT_FIRST_SUMMARY_RECORD : fward;
}

void set_type2_layout(const IndexSource& source, Segment& segment) {
    std::vector<double> trailer(TYPE2_TRAILER);
    daf::read_doubles(source.file, segment.end_addr - TYPE2_TRAILER, trailer,
                      source.order);
    segment.init_sec = trailer[0];
    segment.intlen = trailer[1];
    const double rsize = trailer[2];
    // Validate rsize before casting: finite, positive, within a sane range.
    if (!std::isfinite(rsize) || rsize < TYPE2_MIN_RSIZE ||
        rsize > TYPE2_MAX_RSIZE) {
        throw std::runtime_error("Invalid SPK Type 2 rsize: " +
                                 std::to_string(rsize));
    }
    segment.rsize = static_cast<int>(rsize);
    segment.order = (segment.rsize - TYPE2_RECORD_HEADER) / AXES - 1;
    segment.n_comp = AXES;
}

void set_type21_layout(const IndexSource& source, Segment& segment) {
    // The record size comes from N in the first record (midpoint, radius, N).
    std::vector<double> header(TYPE21_RECORD_HEADER);
    daf::read_doubles(source.file, segment.start_addr - 1, header,
                      source.order);
    segment.init_sec = header[0] - header[1];
    segment.intlen = header[1] * 2.0;
    const int n = static_cast<int>(header[2]);
    segment.rsize = TYPE21_RECORD_HEADER + AXES * n + AXES * n;
    std::cout << "[SPK] Type 21 Init: Body=" << segment.body_id << " N=" << n
              << " rsize=" << segment.rsize << " Mid=" << header[0] << "\n";
}

Segment segment_of(const char* summary, daf::ByteOrder order) {
    Segment segment;
    segment.start_et = daf::value_at<double>(summary, order);
    segment.end_et = daf::value_at<double>(summary + sizeof(double), order);
    const char* ints = summary + SUMMARY_INTS_OFFSET;
    std::array<int*, SPK_NI> fields = {&segment.body_id,    &segment.center_id,
                                       &segment.frame_id,   &segment.type,
                                       &segment.start_addr, &segment.end_addr};
    for (int* field : fields) {
        *field = daf::value_at<int>(ints, order);
        ints += sizeof(int);
    }
    return segment;
}

void add_segment(const IndexSource& source, const char* summary,
                 std::multimap<int, Segment>& segments) {
    Segment segment = segment_of(summary, source.order);
    if (segment.type == TYPE_CHEBYSHEV) set_type2_layout(source, segment);
    if (segment.type == TYPE_EXTENDED) set_type21_layout(source, segment);
    segments.insert({segment.body_id, segment});
}

/// Adds the segments of a summary record; returns the next record or 0.
int add_summary_record(const IndexSource& source,
                       const std::vector<char>& record,
                       std::multimap<int, Segment>& segments) {
    const int next =
        static_cast<int>(daf::value_at<double>(record.data(), source.order));
    const int count = static_cast<int>(
        daf::value_at<double>(record.data() + NSUM_OFFSET, source.order));
    if (count > 0 && count <= MAX_SUMMARIES)
        for (int i = 0; i < count; ++i)
            add_segment(source,
                        record.data() + SUMMARIES_OFFSET + i * SUMMARY_SIZE,
                        segments);
    return (next > 0) ? next : 0;
}

}  // namespace

std::multimap<int, SPKReader::SPKSegment> read_segment_index(
    std::istream& file, daf::ByteOrder order) {
    const IndexSource source{file, order};
    std::multimap<int, Segment> segments;
    std::vector<char> record(RECORD_SIZE);
    daf::read_record(file, 1, record);
    int current = first_summary_record(record, order);
    while (current > 0 && daf::read_record(file, current, record))
        current = add_summary_record(source, record, segments);
    return segments;
}

}  // namespace astdyn::io::spk

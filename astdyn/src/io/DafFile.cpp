/**
 * @file DafFile.cpp
 * @brief Byte order and record reading of DAF files.
 */

#include "DafFile.hpp"

#include <bit>

#include "SpkConstants.hpp"

namespace astdyn::io::daf {
namespace {

using namespace spk;

bool is_spk_layout(int nd, int ni) { return nd == SPK_ND && ni == SPK_NI; }

}  // namespace

ByteOrder byte_order_of(std::istream& file) {
    std::vector<char> record(RECORD_SIZE);
    file.read(record.data(), RECORD_SIZE);
    const int nd = value_at<int>(record.data() + ND_OFFSET, {});
    const int ni = value_at<int>(record.data() + NI_OFFSET, {});
    if (is_spk_layout(nd, ni)) return {false};
    if (is_spk_layout(swap_bytes(nd), swap_bytes(ni))) return {true};
    // Unknown layout: assume little-endian (LTL-IEEE) data.
    return {std::endian::native == std::endian::big};
}

bool read_record(std::istream& file, int record_index,
                 std::vector<char>& record) {
    file.seekg(static_cast<long long>(record_index - 1) * RECORD_SIZE,
               std::ios::beg);
    return static_cast<bool>(file.read(record.data(), RECORD_SIZE));
}

void read_doubles(std::istream& file, long long first,
                  std::vector<double>& values, ByteOrder order) {
    file.seekg(first * DOUBLE_SIZE, std::ios::beg);
    file.read(reinterpret_cast<char*>(values.data()),
              static_cast<std::streamsize>(values.size()) * DOUBLE_SIZE);
    if (!order.is_swapped) return;
    for (double& value : values) value = swap_bytes(value);
}

}  // namespace astdyn::io::daf

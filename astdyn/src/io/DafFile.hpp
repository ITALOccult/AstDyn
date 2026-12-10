#pragma once
/// Byte-level reading of DAF files (the container of SPK ephemerides).

#include <algorithm>
#include <array>
#include <cstring>
#include <istream>
#include <vector>

namespace astdyn::io::daf {

/// Whether the numbers of the file must be byte-swapped on this machine.
struct ByteOrder {
    bool is_swapped = false;
};

/// Byte order from the file record read at the current position.
ByteOrder byte_order_of(std::istream& file);

/// @p value with its bytes in reverse order.
template <typename T>
T swap_bytes(T value) {
    std::array<unsigned char, sizeof(T)> bytes;
    std::memcpy(bytes.data(), &value, sizeof(T));
    std::reverse(bytes.begin(), bytes.end());
    std::memcpy(&value, bytes.data(), sizeof(T));
    return value;
}

/// @p value as written at @p bytes, in machine order.
template <typename T>
T value_at(const char* bytes, ByteOrder order) {
    T value;
    std::memcpy(&value, bytes, sizeof(T));
    return order.is_swapped ? swap_bytes(value) : value;
}

/// Reads record @p record_index (from 1); false when it cannot be read.
bool read_record(std::istream& file, int record_index,
                 std::vector<char>& record);

/// Reads values.size() doubles from double offset @p first (from 0).
void read_doubles(std::istream& file, long long first,
                  std::vector<double>& values, ByteOrder order);

}  // namespace astdyn::io::daf

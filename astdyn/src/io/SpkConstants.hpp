#pragma once
/// Layout of DAF/SPK files and of the SPK segment types read by SPKReader.

#include <Eigen/Dense>
#include <cstddef>

namespace astdyn::io::spk {

/// Position and velocity.
inline constexpr int STATE_SIZE = 6;
inline constexpr int AXES = 3;
using StateVector = Eigen::Matrix<double, STATE_SIZE, 1>;

/// DAF records are 1024 bytes; addresses count doubles from 1.
inline constexpr int RECORD_SIZE = 1024;
inline constexpr long long DOUBLE_SIZE = sizeof(double);

/// File record: ND and NI (ints) and FWARD, the first summary record.
inline constexpr std::size_t ND_OFFSET = 8;
inline constexpr std::size_t NI_OFFSET = 12;
inline constexpr std::size_t FWARD_OFFSET = 76;
inline constexpr int SPK_ND = 2;
inline constexpr int SPK_NI = 6;
inline constexpr int DEFAULT_FIRST_SUMMARY_RECORD = 2;

/// Summary record: NEXT, PREV, NSUM, then summaries of ND doubles and NI
/// ints (body, center, frame, type, start address, end address).
inline constexpr std::size_t NSUM_OFFSET = 16;
inline constexpr std::size_t SUMMARIES_OFFSET = 24;
inline constexpr std::size_t SUMMARY_SIZE = 40;
inline constexpr std::size_t SUMMARY_INTS_OFFSET = 16;
inline constexpr int MAX_SUMMARIES = 250;

/// Segment types.
inline constexpr int TYPE_CHEBYSHEV = 2;
inline constexpr int TYPE_HERMITE = 13;
inline constexpr int TYPE_EXTENDED = 21;

/// Type 2: records MID, RADIUS, coefficients; trailer INIT, INTLEN, RSIZE, N.
inline constexpr int TYPE2_TRAILER = 4;
inline constexpr int TYPE2_RECORD_HEADER = 2;
inline constexpr double TYPE2_MIN_RSIZE = 2.0;
inline constexpr double TYPE2_MAX_RSIZE = 1e6;

/// Type 21 as SPKReader reads it: MID, RADIUS, N, then 3N position and 3N
/// velocity Chebyshev coefficients.
inline constexpr int TYPE21_RECORD_HEADER = 3;

/// Type 13 trailer: window size, N.
inline constexpr int TYPE13_TRAILER = 2;

/// Cubic Hermite basis: H00 = 2t^3 - 3t^2 + 1, H10 = t^3 - 2t^2 + t,
/// H01 = -2t^3 + 3t^2, H11 = t^3 - t^2, and their derivatives
/// 6t^2 - 6t, 3t^2 - 4t + 1, -6t^2 + 6t, 3t^2 - 2t.
inline constexpr double HERMITE_SQUARE = 3.0;
inline constexpr double HERMITE_SLOPE = 6.0;
inline constexpr double HERMITE_H10_SLOPE = 4.0;

}  // namespace astdyn::io::spk

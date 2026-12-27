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
/// Records read together: ~5.6 years of an asteroid of sb441, 13 kB.
inline constexpr int TYPE2_BLOCK_RECORDS = 64;

/// Types 13 and 21 store N epochs after the records, then every 100th
/// epoch as a directory, then a trailer of two numbers ending with N.
inline constexpr int EPOCH_TRAILER = 2;
inline constexpr int EPOCH_DIRECTORY_STEP = 100;

/// Type 13 trailer: window size minus one, N. Records are states.
inline constexpr int TYPE13_RECORD_SIZE = STATE_SIZE;

/// Type 21 trailer: MAXDIM, N. A record (difference line) holds TL, the
/// MAXDIM step sizes G, the reference position and velocity interleaved
/// (x, vx, y, vy, z, vz), the MAXDIM x 3 difference table DT (column by
/// column), KQMAX1 and the three integration orders KQ: 4 MAXDIM + 11.
inline constexpr int TYPE21_DT_COLUMNS = 3;
inline constexpr int TYPE21_TABLES = 4;
inline constexpr int TYPE21_FIXED_SIZE = 11;
inline constexpr int TYPE21_STEPS_OFFSET = 1;
inline constexpr int TYPE21_REFERENCE_OFFSET = 1;
inline constexpr int TYPE21_TABLE_OFFSET = 7;

}  // namespace astdyn::io::spk

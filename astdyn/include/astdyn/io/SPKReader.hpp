#ifndef ASTDYN_IO_SPKREADER_HPP
#define ASTDYN_IO_SPKREADER_HPP

#include <string>
#include <fstream>
#include <vector>
#include <map>
#include <Eigen/Dense>
#include <mutex>
#include <optional>
#include <span>
#include <unordered_map>

namespace astdyn::io {

/** @brief A file that can be closed between two uses. Windows does not let
 *  anyone delete or replace a file that is open. */
class ReleasableFile {
public:
    /// Opens @p filename ("~" is the home folder); throws when it cannot.
    explicit ReleasableFile(const std::string& filename);
    /// Closes the file; the next reading opens it again.
    void release_file();
    /// Opens a released file now, so that a missing one is an error here.
    void reopen_file();

protected:
    /// The file, open: file_mutex_ must be held.
    std::ifstream& opened_file();

    std::string filename_;
    std::ifstream file_;  ///< read it through opened_file()
    mutable std::mutex file_mutex_;  // Mutex for thread-safety
};

/** @brief The kernel file: its segments and their records. */
class SPKSegmentFile : public ReleasableFile {
public:
    /// Bodies, type and addresses of a segment.
    struct SPKSegmentSummary {
        int body_id;
        int center_id;
        int frame_id;
        int type;
        int start_addr;
        int end_addr;
    };

    struct SPKSegment : SPKSegmentSummary {
        double start_et;
        double end_et;

        // Type specific params
        double init_sec = 0;
        double intlen = 0;
        int rsize = 0;
        int order = 0;
        int n_comp = 3;
    };

    explicit SPKSegmentFile(const std::string& filename);
    ~SPKSegmentFile();
    int getCenter(int target_id) const;
    std::vector<int> getAvailableIDs() const;
    std::vector<SPKSegment> getSegments() const;

protected:
    /// Consecutive records of a body. One record at a time, the stages of an
    /// integrator, which go back and forth over weeks, reread the file at
    /// almost every step.
    struct Type2Block {
        const SPKSegment* seg = nullptr;
        int first_index = 0;
        std::vector<double> coeffs;
    };

    bool is_swapped_ = false;        ///< file numbers in the other byte order
    std::multimap<int, SPKSegment> segments_;
    std::unordered_map<int, Type2Block> type2_blocks_;
    /// The type 2 record that covers @p et, valid until the next call.
    std::span<const double> record_at(const SPKSegment& seg, double et);
    void load_block(const SPKSegment& seg, int index, Type2Block& block);
};

/**
 * @brief Native SPK (BSP) file reader
 *
 * Supports Type 2 (Chebyshev) and Type 13 (Hermite) segments.
 * Independent of CSPICE library.
 */
class SPKReader : public SPKSegmentFile {
public:
    using SPKSegmentFile::SPKSegmentFile;

    /**
     * @brief Get state vector (Pos, Vel) for target body at time ET
     * @param target_id NAIF ID of the body
     * @param et Ephemeris time (seconds from J2000 epoch)
     * @return 6D vector [km, km/s] in Ecliptic J2000 frame
     */
    Eigen::Matrix<double, 6, 1> getState(int target_id, double et);

    /// As getState(), or nothing when no segment covers the body at @p et:
    /// for callers that expect it, since an exception costs microseconds.
    std::optional<Eigen::Matrix<double, 6, 1>> findState(int target_id,
                                                         double et);

    // Type 21 handling
    Eigen::Matrix<double, 6, 1> evaluateType21(const SPKSegment& seg,
                                               double et);

private:
    Eigen::Matrix<double, 6, 1> state_in(const SPKSegment& seg, double et);
    Eigen::Matrix<double, 6, 1> evaluateType2(const SPKSegment& seg, double et);
    Eigen::Matrix<double, 6, 1> evaluateType13(const SPKSegment& seg,
                                               double et);
};

}  // namespace astdyn::io

#endif  // ASTDYN_IO_SPKREADER_HPP

#ifndef ASTDYN_IO_SPKREADER_HPP
#define ASTDYN_IO_SPKREADER_HPP

#include <string>
#include <fstream>
#include <vector>
#include <map>
#include <Eigen/Dense>
#include <mutex>

namespace astdyn::io {

/** @brief The kernel file: its segments and their records. */
class SPKSegmentFile {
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
    struct Type2Cache {
        const SPKSegment* seg = nullptr;
        int rec_idx = -1;
        std::vector<double> coeffs;
    };

    std::string filename_;
    std::ifstream file_;
    mutable std::mutex file_mutex_;  // Mutex for thread-safety
    bool is_swapped_ = false;        ///< file numbers in the other byte order
    std::multimap<int, SPKSegment> segments_;
    std::map<int, Type2Cache> type2_cache_;
    const std::vector<double>& record_at(const SPKSegment& seg, double et);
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

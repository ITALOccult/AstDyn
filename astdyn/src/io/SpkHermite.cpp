/**
 * @file SpkHermite.cpp
 * @brief SPK type 13: cubic Hermite interpolation of the two states around
 *        the requested time.
 */

#include "SpkHermite.hpp"

#include <algorithm>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

namespace astdyn::io::spk {
namespace {

/// Layout of a type 13 segment: N records of rsize doubles, then N epochs.
struct HermiteLayout {
    int count;
    int rsize;
};

/// Two consecutive states and their epochs.
struct HermiteNodes {
    double t1;
    double t2;
    Eigen::Vector3d p1, v1, p2, v2;
};

HermiteLayout layout_of(std::istream& file, const SPKReader::SPKSegment& seg,
                        daf::ByteOrder order) {
    // Trailer: window size, N (last).
    std::vector<double> trailer(TYPE13_TRAILER);
    daf::read_doubles(file, seg.end_addr - TYPE13_TRAILER, trailer, order);
    const int count = static_cast<int>(trailer[1]);
    if (count <= 0)
        throw std::runtime_error("Invalid Type 13 N: " + std::to_string(count));
    const int total_doubles = seg.end_addr - seg.start_addr + 1;
    const int data_doubles = total_doubles - count - TYPE13_TRAILER;
    return {count, data_doubles / count};
}

/// Index of the epoch at or before @p et, kept inside [0, N-2].
int interval_of(const std::vector<double>& epochs, double et) {
    const auto after = std::upper_bound(epochs.begin(), epochs.end(), et);
    int index = std::distance(epochs.begin(), after) - 1;
    const int count = static_cast<int>(epochs.size());
    if (index < 0) index = 0;
    if (index >= count - 1) index = count - 2;
    return index;
}

HermiteNodes nodes_of(const std::vector<double>& states, int rsize) {
    HermiteNodes nodes;
    nodes.p1 = Eigen::Vector3d(states[0], states[1], states[2]);
    nodes.v1 =
        Eigen::Vector3d(states[AXES], states[AXES + 1], states[AXES + 2]);
    nodes.p2 =
        Eigen::Vector3d(states[rsize], states[rsize + 1], states[rsize + 2]);
    nodes.v2 = Eigen::Vector3d(states[rsize + AXES], states[rsize + AXES + 1],
                               states[rsize + AXES + 2]);
    return nodes;
}

HermiteNodes read_nodes(std::istream& file, const SPKReader::SPKSegment& seg,
                        double et, daf::ByteOrder order) {
    const HermiteLayout layout = layout_of(file, seg, order);
    std::vector<double> epochs(layout.count);
    daf::read_doubles(file, seg.end_addr - TYPE13_TRAILER - layout.count,
                      epochs, order);
    const int index = interval_of(epochs, et);
    std::vector<double> states(2 * layout.rsize);
    daf::read_doubles(file, seg.start_addr + index * layout.rsize - 1, states,
                      order);
    HermiteNodes nodes = nodes_of(states, layout.rsize);
    nodes.t1 = epochs[index];
    nodes.t2 = epochs[index + 1];
    return nodes;
}

Eigen::Vector3d hermite_position(const HermiteNodes& nodes, double tau,
                                 double dt) {
    const double tau2 = tau * tau;
    const double tau3 = tau2 * tau;
    const double h00 = 2 * tau3 - HERMITE_SQUARE * tau2 + 1;
    const double h10 = tau3 - 2 * tau2 + tau;
    const double h01 = -2 * tau3 + HERMITE_SQUARE * tau2;
    const double h11 = tau3 - tau2;
    return h00 * nodes.p1 + h10 * dt * nodes.v1 + h01 * nodes.p2 +
           h11 * dt * nodes.v2;
}

Eigen::Vector3d hermite_velocity(const HermiteNodes& nodes, double tau,
                                 double dt) {
    const double tau2 = tau * tau;
    const double dh00 = HERMITE_SLOPE * tau2 - HERMITE_SLOPE * tau;
    const double dh10 = HERMITE_SQUARE * tau2 - HERMITE_H10_SLOPE * tau + 1;
    const double dh01 = -HERMITE_SLOPE * tau2 + HERMITE_SLOPE * tau;
    const double dh11 = HERMITE_SQUARE * tau2 - 2 * tau;
    return (dh00 * nodes.p1 + dh10 * dt * nodes.v1 + dh01 * nodes.p2 +
            dh11 * dt * nodes.v2) /
           dt;
}

}  // namespace

StateVector type13_state(std::istream& file, const SPKReader::SPKSegment& seg,
                         double et, daf::ByteOrder order) {
    const HermiteNodes nodes = read_nodes(file, seg, et, order);
    const double dt = nodes.t2 - nodes.t1;
    const double tau = (et - nodes.t1) / dt;
    StateVector state;
    state << hermite_position(nodes, tau, dt), hermite_velocity(nodes, tau, dt);
    return state;
}

}  // namespace astdyn::io::spk

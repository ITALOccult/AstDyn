/**
 * @file SpkHermite.cpp
 * @brief SPK type 13: Hermite interpolation of the window of states (with
 *        the window size of the segment) around the requested time.
 */

#include "SpkHermite.hpp"

#include <algorithm>
#include <iterator>
#include <vector>

#include "SpkEpochs.hpp"

namespace astdyn::io::spk {
namespace {

/// Epochs, values and slopes of the window for one coordinate.
struct HermiteSamples {
    std::vector<double> epochs;
    std::vector<double> values;
    std::vector<double> slopes;
};

/// Value and first derivative of an interpolating polynomial.
struct ValueAndSlope {
    double value;
    double slope;
};

// An odd window is centred on the nearest epoch; an even one on the
// interval that holds et (SPICE spkr13).
int first_of_window(const std::vector<double>& epochs, double et,
                    int window) {
    const int low = static_cast<int>(std::distance(
                        epochs.begin(),
                        std::upper_bound(epochs.begin(), epochs.end(), et))) -
                    1;
    const int count = static_cast<int>(epochs.size());
    int first = low - window / 2 + 1;
    if (window % 2 == 1) {
        const bool is_next_nearer =
            low + 1 < count &&
            (low < 0 || epochs[low + 1] - et < et - epochs[low]);
        first = (is_next_nearer ? low + 1 : low) - window / 2;
    }
    return std::clamp(first, 0, count - window);
}

// Newton divided differences on the nodes taken twice (value and slope).
std::vector<double> hermite_coefficients(const HermiteSamples& samples,
                                         const std::vector<double>& nodes) {
    const int size = static_cast<int>(nodes.size());
    std::vector<double> c(size);
    for (int k = 0; k < size; ++k) c[k] = samples.values[k / 2];
    for (int order = 1; order < size; ++order) {
        for (int k = size - 1; k >= order; --k) {
            const double span = nodes[k] - nodes[k - order];
            c[k] = (span == 0.0) ? samples.slopes[k / 2]
                                 : (c[k] - c[k - 1]) / span;
        }
    }
    return c;
}

ValueAndSlope hermite_at(const HermiteSamples& samples, double et) {
    std::vector<double> nodes;
    for (double epoch : samples.epochs) nodes.insert(nodes.end(), 2, epoch);
    const std::vector<double> c = hermite_coefficients(samples, nodes);
    ValueAndSlope result{c.back(), 0.0};
    for (int k = static_cast<int>(nodes.size()) - 2; k >= 0; --k) {
        result.slope = result.slope * (et - nodes[k]) + result.value;
        result.value = result.value * (et - nodes[k]) + c[k];
    }
    return result;
}

HermiteSamples samples_of(const std::vector<double>& states,
                          std::vector<double> epochs, int axis) {
    HermiteSamples samples{std::move(epochs), {}, {}};
    for (std::size_t k = 0; k < samples.epochs.size(); ++k) {
        samples.values.push_back(states[k * TYPE13_RECORD_SIZE + axis]);
        samples.slopes.push_back(
            states[k * TYPE13_RECORD_SIZE + AXES + axis]);
    }
    return samples;
}

/// Consecutive records of a type 13 segment.
struct RecordSpan {
    int first = 0;
    int count = 0;
};

static std::vector<double> states_of(std::istream& file,
                                     const SPKReader::SPKSegment& seg,
                                     const RecordSpan& span,
                                     daf::ByteOrder order) {
    std::vector<double> states(span.count * TYPE13_RECORD_SIZE);
    daf::read_doubles(file,
                      seg.start_addr - 1 + span.first * TYPE13_RECORD_SIZE,
                      states, order);
    return states;
}

/// Position and velocity at @p et through @p states at @p epochs.
static StateVector interpolated_state(const std::vector<double>& states,
                                      const std::vector<double>& epochs,
                                      double et) {
    StateVector state;
    for (int axis = 0; axis < AXES; ++axis) {
        const ValueAndSlope fit =
            hermite_at(samples_of(states, epochs, axis), et);
        state[axis] = fit.value;
        state[axis + AXES] = fit.slope;
    }
    return state;
}

}  // namespace

StateVector type13_state(std::istream& file, const SPKReader::SPKSegment& seg,
                         double et, daf::ByteOrder order) {
    const EpochTrailer trailer = trailer_of(file, seg, order);
    const std::vector<double> epochs =
        epochs_of(file, seg, {TYPE13_RECORD_SIZE, trailer.count}, order);
    RecordSpan span{0, std::min(trailer.size + 1, trailer.count)};
    span.first = first_of_window(epochs, et, span.count);
    return interpolated_state(
        states_of(file, seg, span, order),
        {epochs.begin() + span.first, epochs.begin() + span.first + span.count},
        et);
}

}  // namespace astdyn::io::spk

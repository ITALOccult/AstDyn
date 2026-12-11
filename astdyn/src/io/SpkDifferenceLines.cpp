/**
 * @file SpkDifferenceLines.cpp
 * @brief SPK type 21: evaluation of a difference line (modified divided
 *        differences of the JPL integrator), a port of SPICE spke21.
 */

#include "SpkDifferenceLines.hpp"

#include <algorithm>
#include <iterator>
#include <vector>

#include "SpkEpochs.hpp"

namespace astdyn::io::spk {
namespace {

/// One difference line, with the parts spke21 names.
struct DifferenceLine {
    const std::vector<double>& record;
    int maxdim;

    double tl() const { return record[0]; }
    double step(int j) const { return record[TYPE21_STEPS_OFFSET + j]; }
    double position(int axis) const { return reference(2 * axis); }
    double velocity(int axis) const { return reference(2 * axis + 1); }
    double table(int j, int axis) const {
        return record[maxdim + TYPE21_TABLE_OFFSET + axis * maxdim + j];
    }
    int kqmax1() const { return order_at(0); }
    int kq(int axis) const { return order_at(axis + 1); }

private:
    double reference(int k) const {
        return record[maxdim + TYPE21_REFERENCE_OFFSET + k];
    }
    int order_at(int k) const {
        return static_cast<int>(
            record[TYPE21_TABLES * maxdim + TYPE21_TABLE_OFFSET + k]);
    }
};

/// The FC and WC coefficients of spke21 for DELTA = et - TL.
struct StepRatios {
    std::vector<double> fc;
    std::vector<double> wc;
};

StepRatios step_ratios(const DifferenceLine& line, double delta) {
    const int mq2 = line.kqmax1() - 2;
    StepRatios ratios{std::vector<double>(mq2 + 2, 0.0),
                      std::vector<double>(mq2 + 1, 0.0)};
    double tp = delta;
    for (int j = 1; j <= mq2; ++j) {
        ratios.fc[j + 1] = tp / line.step(j - 1);
        ratios.wc[j] = delta / line.step(j - 1);
        tp = delta + line.step(j - 1);
    }
    return ratios;
}

// One pass of the W(K) recursion of spke21 (indices from 1, as there).
void update_weights(const StepRatios& ratios, std::vector<double>& w,
                    int ks, int jx) {
    for (int j = 1; j <= jx; ++j)
        w[j + ks] = ratios.fc[j + 1] * w[j + ks - 1] - ratios.wc[j] * w[j + ks];
}

double weighted_sum(const DifferenceLine& line, const std::vector<double>& w,
                    int ks, int axis) {
    double sum = 0.0;
    for (int j = line.kq(axis); j >= 1; --j)
        sum += line.table(j - 1, axis) * w[j + ks];
    return sum;
}

StateVector line_state(const DifferenceLine& line, double et) {
    const double delta = et - line.tl();
    const StepRatios ratios = step_ratios(line, delta);
    std::vector<double> w(2 * line.kqmax1() + 2, 0.0);
    for (int j = 1; j <= line.kqmax1(); ++j) w[j] = 1.0 / j;
    int jx = 0;
    for (int ks = line.kqmax1() - 1; ks >= 2; --ks)
        update_weights(ratios, w, ks, ++jx);
    StateVector state;
    for (int axis = 0; axis < AXES; ++axis)
        state[axis] = line.position(axis) +
                      delta * (line.velocity(axis) +
                               delta * weighted_sum(line, w, 1, axis));
    update_weights(ratios, w, 1, jx);
    for (int axis = 0; axis < AXES; ++axis)
        state[axis + AXES] =
            line.velocity(axis) + delta * weighted_sum(line, w, 0, axis);
    return state;
}

// The first record whose final epoch is not before et (SPICE spkr21).
int record_index(const std::vector<double>& final_epochs, double et) {
    const auto at = std::lower_bound(final_epochs.begin(),
                                     final_epochs.end(), et);
    const int index =
        static_cast<int>(std::distance(final_epochs.begin(), at));
    return std::min(index, static_cast<int>(final_epochs.size()) - 1);
}

}  // namespace

StateVector type21_state(std::istream& file, const SPKReader::SPKSegment& seg,
                         double et, daf::ByteOrder order) {
    const EpochTrailer trailer = trailer_of(file, seg, order);
    const int maxdim = trailer.size;
    const EpochLayout layout{TYPE21_TABLES * maxdim + TYPE21_FIXED_SIZE,
                             trailer.count};
    const std::vector<double> epochs = epochs_of(file, seg, layout, order);
    const std::vector<double> record =
        record_of(file, seg, {layout, record_index(epochs, et)}, order);
    return line_state(DifferenceLine{record, maxdim}, et);
}

}  // namespace astdyn::io::spk

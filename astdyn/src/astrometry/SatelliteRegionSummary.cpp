/**
 * @file SatelliteRegionSummary.cpp
 * @brief Quantiles of the satellite search region samples.
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "astdyn/astrometry/SatelliteSearchConstants.hpp"

#include <algorithm>
#include <cmath>

namespace astdyn::astrometry::satellite {

namespace {

double quantile(std::vector<double> values, double fraction) {
    if (values.empty()) return 0.0;
    const auto index = static_cast<std::size_t>(
        fraction * static_cast<double>(values.size() - 1));
    std::nth_element(values.begin(), values.begin() + static_cast<long>(index),
                     values.end());
    return values[index];
}

}  // namespace

RegionSummary summarize_region(const std::vector<OffsetSample>& samples) {
    std::vector<double> cross_abs_km, radial_km, radius_km;
    for (const auto& s : samples) {
        cross_abs_km.push_back(std::abs(s.cross_track_km));
        radial_km.push_back(std::hypot(s.xi_km, s.eta_km));
        radius_km.push_back(s.satellite_radius_km);
    }
    RegionSummary summary;
    summary.cross_track_68_km = quantile(cross_abs_km, QUANTILE_68);
    summary.cross_track_95_km = quantile(cross_abs_km, QUANTILE_95);
    summary.cross_track_max_km = quantile(cross_abs_km, 1.0);
    summary.radial_68_km = quantile(radial_km, QUANTILE_68);
    summary.radial_95_km = quantile(radial_km, QUANTILE_95);
    summary.satellite_radius_median_km = quantile(radius_km, MEDIAN_QUANTILE);
    return summary;
}

std::vector<OffsetSample> samples_of_interval(
    const std::vector<OffsetSample>& samples, int interval_index) {
    std::vector<OffsetSample> selected;
    for (const auto& s : samples) {
        if (s.interval_index == interval_index) selected.push_back(s);
    }
    return selected;
}

}  // namespace astdyn::astrometry::satellite

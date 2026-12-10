#include "astdyn/astrometry/SPKChebyshevEphemeris.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/astrometry/ChebyshevDefaults.hpp"
#include "astdyn/catalog/CatalogIntegration.hpp"
#include "astdyn/core/Constants.hpp"
#include <stdexcept>
#include <cmath>

namespace astdyn::astrometry {

SPKChebyshevEphemeris::SPKChebyshevEphemeris(int naif_id, io::SPKReader& reader,
                                             const ChebyshevWindow& window,
                                             const AstDynConfig& config)
    : start_epoch_(window.start), end_epoch_(window.end) {
    jd_start_ = window.start.jd();
    jd_end_ = window.end.jd();

    // Daily segments centred on midnight, one day long, until the window end
    // is covered: the last one must reach jd_end_, or a search that walks
    // the window segment by segment never gets there.
    for (double center_jd =
             first_segment_start() + DAILY_SEGMENT_HALF_SPAN_DAYS;
         center_jd - DAILY_SEGMENT_HALF_SPAN_DAYS < jd_end_; center_jd += 1.0) {
        segments_.push_back(catalog::fit_chebyshev_spk(
            reader, naif_id,
            {time::EpochTDB::from_jd(center_jd), 1.0, window.degree},
            config.ephemeris_file));
    }
}

double SPKChebyshevEphemeris::first_segment_start() const {
    using constants::JD_MIDNIGHT_OFFSET;
    return std::floor(jd_start_ - JD_MIDNIGHT_OFFSET) + JD_MIDNIGHT_OFFSET -
           DAILY_SEGMENT_HALF_SPAN_DAYS;
}

std::tuple<double, double, double> SPKChebyshevEphemeris::evaluate(
    time::EpochTDB epoch) const {
    return get_segment(epoch).evaluate_all(epoch.jd());
}

std::pair<std::tuple<double, double, double>,
          std::tuple<double, double, double>>
SPKChebyshevEphemeris::evaluate_full(time::EpochTDB epoch) const {
    return get_segment(epoch).evaluate_full(epoch.jd());
}

const catalog::ChebyshevSegment& SPKChebyshevEphemeris::get_segment(
    time::EpochTDB epoch) const {
    double jd = epoch.jd();
    if (jd < jd_start_ || jd > jd_end_) {
        throw std::out_of_range("SPKChebyshevEphemeris: epoch out of range");
    }

    // Counted from the start of the first segment, not from its centre.
    size_t idx = static_cast<size_t>(std::floor(jd - first_segment_start()));
    if (idx >= segments_.size()) {
        idx = segments_.size() - 1;
    }
    return segments_[idx];
}

}  // namespace astdyn::astrometry

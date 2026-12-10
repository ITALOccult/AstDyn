#ifndef ASTDYN_ASTROMETRY_SPK_CHEBYSHEV_EPHEMERIS_HPP
#define ASTDYN_ASTROMETRY_SPK_CHEBYSHEV_EPHEMERIS_HPP

#include "astdyn/astrometry/ChebyshevWindow.hpp"
#include "astdyn/astrometry/IChebyshevEphemeris.hpp"
#include "astdyn/io/SPKReader.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"
#include <vector>
#include <memory>

namespace astdyn {
struct AstDynConfig;
}

namespace astdyn::astrometry {

class SPKChebyshevEphemeris : public IChebyshevEphemeris {
public:
    /// Daily segments fitted to body @p naif_id of @p reader over @p window,
    /// seen from the Earth of the planetary ephemeris configured in @p config.
    SPKChebyshevEphemeris(int naif_id, io::SPKReader& reader,
                          const ChebyshevWindow& window,
                          const AstDynConfig& config);

    std::tuple<double, double, double> evaluate(
        time::EpochTDB epoch) const override;

    std::pair<std::tuple<double, double, double>,
              std::tuple<double, double, double>>
    evaluate_full(time::EpochTDB epoch) const override;

    time::EpochTDB start_epoch() const override { return start_epoch_; }
    time::EpochTDB end_epoch() const override { return end_epoch_; }
    size_t num_segments() const override { return segments_.size(); }
    const catalog::ChebyshevSegment& get_segment(
        time::EpochTDB epoch) const override;

private:
    /// JD at which the first (midnight-centred) segment starts.
    [[nodiscard]] double first_segment_start() const;

    std::vector<catalog::ChebyshevSegment> segments_;
    time::EpochTDB start_epoch_;
    time::EpochTDB end_epoch_;
    double jd_start_;
    double jd_end_;
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_SPK_CHEBYSHEV_EPHEMERIS_HPP

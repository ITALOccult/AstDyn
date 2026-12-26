#ifndef ASTDYN_ASTROMETRY_SPK_CHEBYSHEV_EPHEMERIS_HPP
#define ASTDYN_ASTROMETRY_SPK_CHEBYSHEV_EPHEMERIS_HPP

#include "astdyn/astrometry/ChebyshevWindow.hpp"
#include "astdyn/astrometry/ChebyshevSegmentSeries.hpp"
#include "astdyn/io/SPKReader.hpp"
#include "astdyn/catalog/CatalogTypes.hpp"
#include <vector>
#include <memory>

namespace astdyn {
struct AstDynConfig;
}

namespace astdyn::astrometry {

class SPKChebyshevEphemeris : public ChebyshevSegmentSeries {
public:
    /// Daily segments fitted to body @p naif_id of @p reader over @p window,
    /// seen from the Earth of the planetary ephemeris configured in @p config.
    SPKChebyshevEphemeris(int naif_id, io::SPKReader& reader,
                          const ChebyshevWindow& window,
                          const AstDynConfig& config);

    const catalog::ChebyshevSegment& get_segment(
        time::EpochTDB epoch) const override;

private:
    /// JD at which the first (midnight-centred) segment starts.
    [[nodiscard]] double first_segment_start() const;
};

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_SPK_CHEBYSHEV_EPHEMERIS_HPP

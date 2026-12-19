#include "../astrometry/OccultationStarErrors.hpp"
#include "StarArchiveQueries.hpp"
#include "astdyn/ephemeris/CelestialBody.hpp"
#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/io/NetworkPolicy.hpp"
#include "astdyn/star/StarDataProvider.hpp"

#include <iostream>

namespace astdyn::star {

EphemerisStarDataProvider::EphemerisStarDataProvider(
    std::shared_ptr<ephemeris::PlanetaryEphemeris> ephemeris)
    : ephemeris_(std::move(ephemeris)) {}

std::optional<ObserverGeometry> EphemerisStarDataProvider::geometry(
    time::EpochTDB t) const {
    using ephemeris::CelestialBody;
    if (!ephemeris_) return std::nullopt;
    return ObserverGeometry{
        ephemeris_->getState(CelestialBody::EARTH, t).position.to_eigen_si(),
        ephemeris_->getState(CelestialBody::SUN, t).position.to_eigen_si()};
}

catalog::Star EphemerisStarDataProvider::with_formal_errors(
    const catalog::Star& star) const {
    return astrometry::occultation::with_formal_errors(star);
}

/// A comparison is an extra: without the network it is left out, and said.
std::vector<ReferenceStar> EphemerisStarDataProvider::reference_stars(
    const catalog::Star& star) const {
    if (io::is_offline_mode()) {
        std::cerr << "[star] off line: no catalogue comparison\n";
        return {};
    }
    try {
        return archive::reference_stars(star.source_id);
    } catch (const std::exception& error) {
        std::cerr << "[star] catalogue comparison failed: " << error.what()
                  << "\n";
        return {};
    }
}

}  // namespace astdyn::star

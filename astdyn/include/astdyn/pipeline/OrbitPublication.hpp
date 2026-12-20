/**
 * @file OrbitPublication.hpp
 * @brief ITALOccult orbits as .eq1 files, with what changed since the last.
 */
#ifndef ASTDYN_PIPELINE_ORBIT_PUBLICATION_HPP
#define ASTDYN_PIPELINE_ORBIT_PUBLICATION_HPP

#include <string>

#include "astdyn/AstDynEngineTypes.hpp"
#include "astdyn/io/CovarianceIO.hpp"
#include "astdyn/pipeline/Orbit.hpp"

namespace astdyn::pipeline {

/// What a published .eq1 says about its fit, besides the orbit.
struct PublicationHeader {
    std::string fit_date_utc;  ///< ISO 8601, when the fit was made
    std::string profile;       ///< fit.profile: italoccult or legacy
};

/**
 * @brief @p orbit as AstDyS equinoctial elements (a AU, lambda deg, epoch
 *        MJD TT) with its covariance in the same elements.
 *
 * load_orbit_eq1() of what io::format_eq1() writes from it gives the
 * elements and the Cartesian covariance of @p orbit back.
 */
[[nodiscard]] io::AstDysOrbit astdys_orbit_of(const LoadedOrbit& orbit);

/// "observations N, rejected R, RMS x arcsec, Gaia FPR yes|no".
[[nodiscard]] std::string fit_summary(const astrometry::OrbitUsed& fit);

/// The .eq1 text of @p orbit, its fit (LoadedOrbit::fit) in the comments.
[[nodiscard]] std::string published_eq1(const std::string& name,
                                        const LoadedOrbit& orbit,
                                        const PublicationHeader& header);

/// How far a new orbit is from the one published before it.
struct OrbitChange {
    double position_km = 0.0;     ///< at the new orbit's epoch
    double velocity_mm_s = 0.0;   ///< at the new orbit's epoch
    double sigma_distance = 0.0;  ///< position change over the new 1-sigma
    double semimajor_axis_km = 0.0;  ///< new minus previous a
    double mean_longitude_mas = 0.0; ///< new minus previous lambda
};

/**
 * @brief The change from @p previous to @p current, @p previous propagated
 *        to the epoch of @p current with the forces of @p config.
 */
[[nodiscard]] OrbitChange orbit_change(const LoadedOrbit& previous,
                                       const LoadedOrbit& current,
                                       const AstDynConfig& config);

/// One line of the changelog of an asteroid: date, fit, change.
[[nodiscard]] std::string changelog_line(const LoadedOrbit& current,
                                         const PublicationHeader& header,
                                         const OrbitChange* change);

}  // namespace astdyn::pipeline

#endif  // ASTDYN_PIPELINE_ORBIT_PUBLICATION_HPP

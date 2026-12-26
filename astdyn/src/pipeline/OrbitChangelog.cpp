/**
 * @file OrbitChangelog.cpp
 * @brief How far a new orbit is from the one published before it.
 */
#include <cmath>
#include <cstdio>

#include "OrbitPublicationConstants.hpp"
#include "astdyn/AstDynEngine.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/pipeline/OrbitPublication.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"

namespace astdyn::pipeline {
namespace {

using namespace orbit_publication;
using Vector6d = Eigen::Matrix<double, STATE_SIZE, 1>;

/// The EQU values of @p kepler (a AU, lambda deg).
Vector6d equinoctial_of(const KeplerianElements& kepler) {
    LoadedOrbit orbit;
    orbit.elements = kepler;
    return astdys_orbit_of(orbit).elements;
}

Vector6d au_state(const KeplerianElements& kepler) {
    return propagation::keplerian_to_cartesian(kepler).to_eigen_au_aud();
}

double sigma_distance(const Eigen::Vector3d& delta_au,
                      const std::optional<astdyn::Matrix6d>& covariance) {
    if (!covariance) return 0.0;
    const Eigen::Matrix3d position =
        covariance->topLeftCorner<SPACE_DIMENSIONS, SPACE_DIMENSIONS>();
    return std::sqrt(delta_au.dot(position.ldlt().solve(delta_au)));
}

/// Difference of two angles in degrees, in (-180, 180].
double angle_difference_deg(double to_deg, double from_deg) {
    const double difference = std::fmod(to_deg - from_deg, FULL_TURN_DEG);
    if (difference > HALF_TURN_DEG) return difference - FULL_TURN_DEG;
    if (difference <= -HALF_TURN_DEG) return difference + FULL_TURN_DEG;
    return difference;
}

void add_element_change(OrbitChange& change, const KeplerianElements& from,
                        const KeplerianElements& to) {
    const Vector6d before = equinoctial_of(from);
    const Vector6d after = equinoctial_of(to);
    change.semimajor_axis_km = (after(0) - before(0)) * constants::AU;
    change.mean_longitude_mas =
        angle_difference_deg(after(MEAN_LONGITUDE_INDEX),
                             before(MEAN_LONGITUDE_INDEX)) * MAS_PER_DEG;
}

}  // namespace

OrbitChange orbit_change(const LoadedOrbit& previous,
                         const LoadedOrbit& current,
                         const AstDynConfig& config) {
    AstDynEngine engine(config);
    engine.set_initial_orbit(previous.elements);
    const auto propagated = engine.propagate_to(current.elements.epoch);
    const Vector6d delta =
        au_state(current.elements) - au_state(propagated);

    OrbitChange change{delta.head<SPACE_DIMENSIONS>().norm() * constants::AU,
                       delta.tail<SPACE_DIMENSIONS>().norm() *
                           (constants::AU / constants::SECONDS_PER_DAY) *
                           MM_PER_KM,
                       sigma_distance(delta.head<SPACE_DIMENSIONS>(),
                                      current.covariance_au_day)};
    add_element_change(change, propagated, current.elements);
    return change;
}

std::string changelog_line(const LoadedOrbit& current,
                           const PublicationHeader& header,
                           const OrbitChange* change) {
    std::string line = header.fit_date_utc + "  " + header.profile + "  " +
                       fit_summary(current.fit) + "  ";
    if (!change) return line + "first version\n";
    char text[LINE_BUFFER_SIZE];
    std::snprintf(text, sizeof text,
                  "change %.1f km, %.2f mm/s (%.1f sigma); a %+.3f km, "
                  "lambda %+.2f mas\n",
                  change->position_km, change->velocity_mm_s,
                  change->sigma_distance, change->semimajor_axis_km,
                  change->mean_longitude_mas);
    return line + text;
}

}  // namespace astdyn::pipeline

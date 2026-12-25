/// Minimum orbit intersection distance and the body conversions of the
/// close approach module.

#include <algorithm>
#include <cmath>

#include "CloseApproachSearch.hpp"
#include "astdyn/close_approach/CloseApproach.hpp"

namespace astdyn::close_approach {

using ephemeris::CelestialBody;
using propagation::KeplerianElements;
using namespace search;

namespace {

/// Smallest squared distance found and where [rad].
struct MoidPoint {
    double distance_sq;
    double f1;
    double f2;
};

/// Node and longitude of perihelion [deg] into Omega and omega [rad].
void set_node_and_perihelion(KeplerianElements& els, double node_deg,
                             double perihelion_longitude_deg) {
    els.longitude_ascending_node = node_deg * constants::DEG_TO_RAD;
    els.argument_perihelion =
        (perihelion_longitude_deg - node_deg) * constants::DEG_TO_RAD;
}

/// Smallest squared distance on a grid of both anomalies.
template <typename DistanceSquared>
static MoidPoint coarse_minimum(DistanceSquared distance_squared) {
    MoidPoint best{MOID_NO_DISTANCE_SQ, 0, 0};
    for (int i = 0; i < MOID_COARSE_STEPS; ++i) {
        const double f1 = i * constants::TWO_PI / MOID_COARSE_STEPS;
        for (int j = 0; j < MOID_COARSE_STEPS; ++j) {
            const double f2 = j * constants::TWO_PI / MOID_COARSE_STEPS;
            const double d2 = distance_squared(f1, f2);
            if (d2 < best.distance_sq) best = {d2, f1, f2};
        }
    }
    return best;
}

/// Smallest squared distance on a finer grid around @p best.
template <typename DistanceSquared>
static double fine_minimum_sq(DistanceSquared distance_squared,
                              const MoidPoint& best) {
    double min_dist_sq = best.distance_sq;
    const double step_fine =
        (MOID_FINE_WIDTH_DEG * constants::DEG_TO_RAD) / MOID_FINE_STEPS;
    for (int i = -MOID_FINE_STEPS; i <= MOID_FINE_STEPS; ++i)
        for (int j = -MOID_FINE_STEPS; j <= MOID_FINE_STEPS; ++j)
            min_dist_sq = std::min(
                min_dist_sq, distance_squared(best.f1 + i * (step_fine / 2.0),
                                              best.f2 + j * (step_fine / 2.0)));
    return min_dist_sq;
}

static auto position_at(KeplerianElements orbit, double mean_anomaly) {
    orbit.mean_anomaly = mean_anomaly;
    return propagation::keplerian_to_cartesian(orbit).position;
}

}  // namespace

CelestialBody celestial_body_of(BodyType body) {
    if (body == BodyType::MOON) return CelestialBody::MOON;
    return static_cast<CelestialBody>(body);
}

std::optional<BodyType> body_type_of(CelestialBody body) {
    if (body == CelestialBody::SUN) return std::nullopt;
    if (body == CelestialBody::MOON) return BodyType::MOON;
    return static_cast<BodyType>(body);
}

double MOIDCalculator::compute_moid(const KeplerianElements& object_orbit,
                                    BodyType planet) {
    KeplerianElements planet_orbit = get_planet_mean_elements(planet);
    return compute_moid(object_orbit, planet_orbit);
}

// Coarse grid over both anomalies, then a finer grid around its minimum.
double MOIDCalculator::compute_moid(const KeplerianElements& orbit1,
                                    const KeplerianElements& orbit2) {
    const auto distance_at = [&](double f1, double f2) {
        return distance_squared(f1, f2, orbit1, orbit2);
    };
    return std::sqrt(fine_minimum_sq(distance_at, coarse_minimum(distance_at)));
}

// f1 and f2 are used as mean anomalies for the path distance search.
double MOIDCalculator::distance_squared(double f1, double f2,
                                        const KeplerianElements& o1,
                                        const KeplerianElements& o2) {
    const auto p1 = position_at(o1, f1);
    const auto p2 = position_at(o2, f2);
    return (p1.to_eigen_si() - p2.to_eigen_si()).squaredNorm();
}

// Bodies without a row (the Moon) stay circular and ecliptic.
KeplerianElements MOIDCalculator::get_planet_mean_elements(BodyType planet) {
    KeplerianElements els;
    els.epoch = time::EpochTDB::from_mjd(constants::MJD2000);
    els.gravitational_parameter = constants::GMS;
    els.semi_major_axis =
        ephemeris::PlanetaryData::getBodyData(celestial_body_of(planet))
            .semi_major_axis;
    els.longitude_ascending_node = 0.0;
    els.argument_perihelion = 0.0;
    els.mean_anomaly = 0.0;
    els.eccentricity = 0.0;
    els.inclination = 0.0;
    const auto row = std::find_if(
        PLANET_MEAN_ORBITS.begin(), PLANET_MEAN_ORBITS.end(),
        [planet](const PlanetMeanOrbit& o) { return o.body == planet; });
    if (row == PLANET_MEAN_ORBITS.end()) return els;
    els.eccentricity = row->eccentricity;
    els.inclination = row->inclination_deg * constants::DEG_TO_RAD;
    set_node_and_perihelion(els, row->node_deg, row->perihelion_longitude_deg);
    return els;
}

}  // namespace astdyn::close_approach

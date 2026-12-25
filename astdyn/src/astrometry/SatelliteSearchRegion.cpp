/**
 * @file SatelliteSearchRegion.cpp
 * @brief Monte Carlo search region of a Gaia binary candidate's satellite.
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "astdyn/astrometry/SatelliteSearchConstants.hpp"
#include "astdyn/core/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

namespace astdyn::astrometry::satellite {

namespace {

/// Separation in primary radii, and the size ratio that goes with that
/// interval.
struct OrbitDraw {
    double separation_rel = 0.0;
    double size_ratio = 0.0;
    int interval_index = 1;
};

/// Admissible separations [primary radii]; unset when high <= low or 0.
struct SeparationBounds {
    double low = 0.0;
    double high = 0.0;

    bool is_set() const { return high > low && high > 0.0; }

    bool admits(double value) const {
        return value > 0.0 && (!is_set() || (value >= low && value <= high));
    }
};

double truncated_normal(const SeparationInterval& sep,
                        const SeparationBounds& bounds, std::mt19937_64& rng) {
    std::normal_distribution<double> normal(sep.mean_rel, sep.sigma_rel);
    for (int attempt = 0; attempt < SEPARATION_MAX_REJECTIONS; ++attempt) {
        const double value = normal(rng);
        if (bounds.admits(value)) return value;
    }
    return bounds.is_set() ? std::clamp(sep.mean_rel, bounds.low, bounds.high)
                           : sep.mean_rel;
}

/// Whether this draw uses the second DR4 separation interval.
bool draws_second_interval(const SatelliteModel& model, std::mt19937_64& rng) {
    if (model.interval1 && model.interval2)
        return std::bernoulli_distribution(INTERVAL_CHOICE_PROBABILITY)(rng);
    return !model.interval1;
}

/// Size ratio of the chosen interval, else of the other one, else 0.
double size_ratio_of(const SatelliteModel& model, int interval) {
    const bool is_second_interval = interval == 2;
    const auto& own_ratio =
        is_second_interval ? model.size_ratio2 : model.size_ratio1;
    const auto& other_ratio =
        is_second_interval ? model.size_ratio1 : model.size_ratio2;
    return own_ratio.value_or(other_ratio.value_or(0.0));
}

OrbitDraw draw_orbit(const SatelliteModel& model, double sigma_scale,
                     std::mt19937_64& rng) {
    const bool use_second = draws_second_interval(model, rng);
    const auto& sep = use_second ? model.interval2 : model.interval1;
    if (!sep)
        throw std::runtime_error(
            "Gaia satellite model: no separation interval");
    const SeparationInterval widened{sep->mean_rel,
                                     sep->sigma_rel * sigma_scale};
    const int interval = use_second ? 2 : 1;
    return {
        truncated_normal(
            widened, {model.min_rel_separation, model.max_rel_separation}, rng),
        size_ratio_of(model, interval), interval};
}

Eigen::Vector3d random_unit_vector(std::mt19937_64& rng) {
    std::normal_distribution<double> normal(0.0, 1.0);
    Eigen::Vector3d direction(normal(rng), normal(rng), normal(rng));
    return direction.normalized();
}

/// Position on a circular orbit of unit radius about @p pole, at a random
/// phase.
Eigen::Vector3d point_on_orbit(const Eigen::Vector3d& pole,
                               std::mt19937_64& rng) {
    const Eigen::Vector3d helper = std::abs(pole.z()) < POLE_HELPER_SWITCH_Z
                                       ? Eigen::Vector3d::UnitZ()
                                       : Eigen::Vector3d::UnitX();
    const Eigen::Vector3d u = pole.cross(helper).normalized();
    const Eigen::Vector3d v = pole.cross(u);
    const double phase_rad =
        std::uniform_real_distribution<double>(0.0, constants::TWO_PI)(rng);
    return std::cos(phase_rad) * u + std::sin(phase_rad) * v;
}

/// East and north unit vectors of the fundamental plane, as in
/// OccultationLogic::compute_fundamental_plane_geometry.
struct PlaneBasis {
    Eigen::Vector3d east;
    Eigen::Vector3d north;
    Eigen::Vector2d cross_track;  ///< unit, in (xi, eta)
};

PlaneBasis plane_basis(const EventGeometry& event) {
    const Eigen::Vector3d star = event.star_direction_icrf.normalized();
    const double star_ra_rad = std::atan2(star.y(), star.x());
    const Eigen::Vector3d east(-std::sin(star_ra_rad), std::cos(star_ra_rad),
                               0.0);
    const Eigen::Vector2d& velocity = event.shadow_velocity_xi_eta;
    if (velocity.norm() <= 0.0)
        throw std::runtime_error("satellite region: zero shadow velocity");
    const Eigen::Vector2d cross_track(-velocity.y() / velocity.norm(),
                                      velocity.x() / velocity.norm());
    return {east, star.cross(east), cross_track};
}

/// Pole of the orbit for one sample: the primary's pole, or a random one.
Eigen::Vector3d orbit_pole(const SatelliteModel& model,
                           double isotropic_fraction, std::mt19937_64& rng) {
    const bool has_pole = model.pole_lon_ecl_deg && model.pole_lat_ecl_deg;
    if (!has_pole || std::bernoulli_distribution(isotropic_fraction)(rng))
        return random_unit_vector(rng);
    return ecliptic_direction_to_icrf(*model.pole_lon_ecl_deg,
                                      *model.pole_lat_ecl_deg);
}

std::discrete_distribution<std::size_t> model_chooser(
    const std::vector<SatelliteModel>& models) {
    std::vector<double> weights;
    for (const auto& model : models) weights.push_back(model.weight);
    return {weights.begin(), weights.end()};
}

/// Draws the sky-plane offsets of the satellite for one event.
struct OffsetSampler {
    const EventGeometry& event;
    const RegionOptions& options;
    PlaneBasis basis;
    /// Kept across draws: std::normal_distribution caches its second value.
    std::normal_distribution<double> path_error_km;

    OffsetSample draw(const SatelliteModel& model, std::mt19937_64& rng) {
        const OrbitDraw orbit =
            draw_orbit(model, options.separation_sigma_scale, rng);
        const double orbit_radius_km =
            orbit.separation_rel * event.primary_radius_km;
        OffsetSample sample = projected(
            orbit_radius_km *
                point_on_orbit(
                    orbit_pole(model, options.isotropic_fraction, rng), rng),
            rng);
        sample.satellite_radius_km = orbit.size_ratio * event.primary_radius_km;
        sample.orbit_radius_km = orbit_radius_km;
        sample.interval_index = orbit.interval_index;
        return sample;
    }

    /// The offset on the fundamental plane, with the error of the path of
    /// the primary added across the track.
    OffsetSample projected(const Eigen::Vector3d& offset_km,
                           std::mt19937_64& rng) {
        OffsetSample sample;
        sample.xi_km = offset_km.dot(basis.east);
        sample.eta_km = offset_km.dot(basis.north);
        sample.cross_track_km =
            basis.cross_track.dot(
                Eigen::Vector2d(sample.xi_km, sample.eta_km)) +
            (options.primary_path_sigma_km > 0.0 ? path_error_km(rng) : 0.0);
        return sample;
    }
};

}  // namespace

Eigen::Vector3d ecliptic_direction_to_icrf(double lon_deg, double lat_deg) {
    const double lon_rad = lon_deg * constants::DEG_TO_RAD;
    const double lat_rad = lat_deg * constants::DEG_TO_RAD;
    const Eigen::Vector3d ecliptic(std::cos(lat_rad) * std::cos(lon_rad),
                                   std::cos(lat_rad) * std::sin(lon_rad),
                                   std::sin(lat_rad));
    // Rotation about x by the J2000 obliquity; the 0.04" between the IAU 2006
    // value and Gaia's own ecliptic is far below any pole uncertainty.
    const Eigen::AngleAxisd rotation(constants::OBLIQUITY_J2000,
                                     Eigen::Vector3d::UnitX());
    return rotation * ecliptic;
}

std::vector<OffsetSample> sample_satellite_offsets(
    const std::vector<SatelliteModel>& models, const EventGeometry& event,
    const RegionOptions& options) {
    if (models.empty()) throw std::runtime_error("satellite region: no models");
    std::mt19937_64 rng(options.seed);
    OffsetSampler sampler{
        event, options, {}, std::normal_distribution<double>(
                                0.0, options.primary_path_sigma_km)};
    auto choose_model = model_chooser(models);
    sampler.basis = plane_basis(event);
    std::vector<OffsetSample> samples(
        static_cast<std::size_t>(options.sample_count));
    std::generate(samples.begin(), samples.end(),
                  [&] { return sampler.draw(models[choose_model(rng)], rng); });
    return samples;
}

}  // namespace astdyn::astrometry::satellite

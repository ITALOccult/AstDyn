/**
 * @file SatelliteSearchRegion.cpp
 * @brief Monte Carlo search region of a Gaia binary candidate's satellite.
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "astdyn/core/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>

namespace astdyn::astrometry::satellite {

namespace {

using Record = std::map<std::string, std::string>;

/// Truncated-normal draws give up after this many rejections and clamp.
constexpr int MAX_REJECTIONS = 64;
constexpr double QUANTILE_68 = 0.6827;
constexpr double QUANTILE_95 = 0.9545;

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    for (std::string field; std::getline(stream, field, ',');)
        fields.push_back(field);
    if (!line.empty() && line.back() == ',') fields.emplace_back();
    return fields;
}

std::optional<double> optional_number(const Record& record,
                                      const std::string& column) {
    const auto it = record.find(column);
    if (it == record.end() || it->second.empty() || it->second == "null")
        return std::nullopt;
    const double value = std::stod(it->second);
    if (!std::isfinite(value)) return std::nullopt;
    return value;
}

double required_number(const Record& record, const std::string& column) {
    const auto value = optional_number(record, column);
    if (!value)
        throw std::runtime_error("Gaia satellite model: missing " + column);
    return *value;
}

std::optional<SeparationInterval> interval(const Record& record,
                                           const std::string& index) {
    const auto mean_rel = optional_number(record, "rel_separation" + index);
    if (!mean_rel || *mean_rel <= 0.0) return std::nullopt;
    const auto sigma_rel =
        optional_number(record, "rel_separation" + index + "_error");
    return SeparationInterval{*mean_rel, sigma_rel.value_or(0.0)};
}

SatelliteModel to_model(const Record& record) {
    SatelliteModel model;
    model.number_mp =
        static_cast<long long>(required_number(record, "number_mp"));
    model.model_number =
        static_cast<int>(optional_number(record, "model_number").value_or(0));
    model.pole_lon_ecl_deg = optional_number(record, "pole_long");
    model.pole_lat_ecl_deg = optional_number(record, "pole_lat");
    model.weight = std::max(
        1, static_cast<int>(optional_number(record, "weight").value_or(1)));
    model.interval1 = interval(record, "1");
    model.interval2 = interval(record, "2");
    model.min_rel_separation =
        optional_number(record, "min_rel_separation").value_or(0.0);
    model.max_rel_separation =
        optional_number(record, "max_rel_separation").value_or(0.0);
    model.size_ratio1 = optional_number(record, "k1");
    model.size_ratio2 = optional_number(record, "k2");
    return model;
}

Record to_record(const std::vector<std::string>& header,
                 const std::vector<std::string>& fields) {
    Record record;
    for (std::size_t i = 0; i < header.size() && i < fields.size(); ++i)
        record[header[i]] = fields[i];
    return record;
}

/// Separation in primary radii, and the size ratio that goes with that
/// interval.
struct OrbitDraw {
    double separation_rel = 0.0;
    double size_ratio = 0.0;
    int interval_index = 1;
};

double truncated_normal(const SeparationInterval& sep, double low, double high,
                        std::mt19937_64& rng) {
    std::normal_distribution<double> normal(sep.mean_rel, sep.sigma_rel);
    const bool has_bounds = high > low && high > 0.0;
    for (int attempt = 0; attempt < MAX_REJECTIONS; ++attempt) {
        const double value = normal(rng);
        if (value > 0.0 && (!has_bounds || (value >= low && value <= high)))
            return value;
    }
    return has_bounds ? std::clamp(sep.mean_rel, low, high) : sep.mean_rel;
}

OrbitDraw draw_orbit(const SatelliteModel& model, double sigma_scale,
                     std::mt19937_64& rng) {
    const bool has_both = model.interval1 && model.interval2;
    const bool use_second =
        has_both ? std::bernoulli_distribution(0.5)(rng) : !model.interval1;
    const auto& sep = use_second ? model.interval2 : model.interval1;
    if (!sep)
        throw std::runtime_error(
            "Gaia satellite model: no separation interval");
    const SeparationInterval widened{sep->mean_rel,
                                     sep->sigma_rel * sigma_scale};
    const auto& own_ratio = use_second ? model.size_ratio2 : model.size_ratio1;
    const auto& other_ratio =
        use_second ? model.size_ratio1 : model.size_ratio2;
    return {truncated_normal(widened, model.min_rel_separation,
                             model.max_rel_separation, rng),
            own_ratio.value_or(other_ratio.value_or(0.0)), use_second ? 2 : 1};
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
    const Eigen::Vector3d helper = std::abs(pole.z()) < 0.9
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

double quantile(std::vector<double> values, double fraction) {
    if (values.empty()) return 0.0;
    const auto index = static_cast<std::size_t>(
        fraction * static_cast<double>(values.size() - 1));
    std::nth_element(values.begin(), values.begin() + static_cast<long>(index),
                     values.end());
    return values[index];
}

using KmInterval = std::pair<double, double>;

bool overlaps_any(const KmInterval& window,
                  const std::vector<KmInterval>& taken) {
    return std::any_of(taken.begin(), taken.end(), [&](const KmInterval& t) {
        return window.first < t.second && t.first < window.second;
    });
}

std::size_t count_inside(const std::vector<double>& sorted_km,
                         const KmInterval& window) {
    const auto first =
        std::lower_bound(sorted_km.begin(), sorted_km.end(), window.first);
    const auto last =
        std::upper_bound(sorted_km.begin(), sorted_km.end(), window.second);
    return static_cast<std::size_t>(std::distance(first, last));
}

/// Widest-coverage window of @p width_km over the still-uncovered sorted
/// offsets that does not overlap a chord already placed. Each sample is tried
/// as the window's left and right edge, so a window can sit flush against a
/// taken one.
std::pair<KmInterval, std::size_t> best_window(
    const std::vector<double>& sorted_km, double width_km,
    const std::vector<KmInterval>& taken) {
    std::pair<KmInterval, std::size_t> best{{0.0, 0.0}, 0};
    for (const double edge_km : sorted_km) {
        for (const KmInterval& window :
             {KmInterval{edge_km, edge_km + width_km},
              KmInterval{edge_km - width_km, edge_km}}) {
            if (overlaps_any(window, taken)) continue;
            const std::size_t count = count_inside(sorted_km, window);
            if (count > best.second) best = {window, count};
        }
    }
    return best;
}

}  // namespace

std::vector<SatelliteModel> read_satellite_models_csv(const std::string& path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Gaia satellite model: cannot open " + path);
    std::string line;
    if (!std::getline(in, line)) return {};
    const auto header = split_csv(line);
    std::vector<SatelliteModel> models;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        models.push_back(to_model(to_record(header, split_csv(line))));
    }
    return models;
}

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
    std::normal_distribution<double> path_error_km(
        0.0, options.primary_path_sigma_km);
    auto choose_model = model_chooser(models);
    const PlaneBasis basis = plane_basis(event);
    std::vector<OffsetSample> samples(
        static_cast<std::size_t>(options.sample_count));
    for (auto& sample : samples) {
        const SatelliteModel& model = models[choose_model(rng)];
        const OrbitDraw orbit =
            draw_orbit(model, options.separation_sigma_scale, rng);
        const double orbit_radius_km =
            orbit.separation_rel * event.primary_radius_km;
        const Eigen::Vector3d offset_km =
            orbit_radius_km *
            point_on_orbit(orbit_pole(model, options.isotropic_fraction, rng),
                           rng);
        sample.xi_km = offset_km.dot(basis.east);
        sample.eta_km = offset_km.dot(basis.north);
        sample.cross_track_km =
            basis.cross_track.dot(
                Eigen::Vector2d(sample.xi_km, sample.eta_km)) +
            (options.primary_path_sigma_km > 0.0 ? path_error_km(rng) : 0.0);
        sample.satellite_radius_km = orbit.size_ratio * event.primary_radius_km;
        sample.orbit_radius_km = orbit_radius_km;
        sample.interval_index = orbit.interval_index;
    }
    return samples;
}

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
    summary.satellite_radius_median_km = quantile(radius_km, 0.5);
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

double effective_chord_width_km(double satellite_radius_km,
                                double minimum_chord_km) {
    const double half_chord_km = 0.5 * minimum_chord_km;
    if (half_chord_km >= satellite_radius_km) return 0.0;
    return 2.0 * std::sqrt(satellite_radius_km * satellite_radius_km -
                           half_chord_km * half_chord_km);
}

std::vector<StationSlot> recommend_stations(
    const std::vector<OffsetSample>& samples, int station_count,
    double chord_width_km) {
    std::vector<double> uncovered_km;
    for (const auto& s : samples) uncovered_km.push_back(s.cross_track_km);
    std::sort(uncovered_km.begin(), uncovered_km.end());
    const double total =
        static_cast<double>(std::max<std::size_t>(samples.size(), 1));
    std::vector<StationSlot> slots;
    double covered = 0.0;
    std::vector<KmInterval> taken;
    for (int i = 0;
         i < station_count && !uncovered_km.empty() && chord_width_km > 0.0;
         ++i) {
        const auto [window, count] =
            best_window(uncovered_km, chord_width_km, taken);
        if (count == 0) break;
        covered += static_cast<double>(count);
        slots.push_back({0.5 * (window.first + window.second),
                         static_cast<double>(count) / total, covered / total});
        taken.push_back(window);
        std::erase_if(uncovered_km, [&](double x) {
            return x >= window.first && x <= window.second;
        });
    }
    return slots;
}

}  // namespace astdyn::astrometry::satellite

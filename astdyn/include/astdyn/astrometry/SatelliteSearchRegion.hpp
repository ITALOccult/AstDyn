/**
 * @file SatelliteSearchRegion.hpp
 * @brief Where the satellite of a Gaia binary candidate can be at an
 * occultation.
 *
 * Gaia DR4 publishes, for each binary candidate found from the wobble of the
 * orbit-fit residuals (table gaiadr4.astrometric_satellite_phys_model), the
 * pole of the primary, the satellite separation in primary radii (two
 * intervals, mean and sigma of a Monte Carlo, plus minimum and maximum) and the
 * size ratio. It assumes the mutual orbit lies in the primary's equatorial
 * plane. It does NOT publish the orbital phase.
 *
 * Why no phase: years separate the Gaia data (2014-2020) from an event, and
 * carrying the phase that far needs the period to about a second; the wobble
 * gives it to minutes or hours. So the region is built with a uniform phase:
 * every orbit becomes an ellipse in the fundamental plane, semi-axes a and
 * a |cos gamma| (gamma = angle between pole and star direction), and the cloud
 * of samples is a probability map, not a point.
 *
 * Observers care about one coordinate only: the offset across the shadow track.
 * With a known plane the satellite crowds towards the edges of the band (it
 * lingers at the ends of the projected ellipse); with an isotropic plane the
 * cross-track offset is uniform on [-a, a] (Archimedes). The mixture fraction
 * covers satellites off the equator (about 1 in 4 radar systems is
 * asynchronous, Margot et al. 2015).
 */
#ifndef ASTDYN_ASTROMETRY_SATELLITE_SEARCH_REGION_HPP
#define ASTDYN_ASTROMETRY_SATELLITE_SEARCH_REGION_HPP

#include <Eigen/Dense>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace astdyn::astrometry::satellite {

/// One separation interval of the DR4 physical model, in primary radii.
struct SeparationInterval {
    double mean_rel = 0.0;
    double sigma_rel = 0.0;
};

/// Which DAMIT-like model of a satellite, and its pole.
struct SatelliteModelPole {
    long long number_mp = 0;
    int model_number = 0;
    /// Absent for about a third of the DR4 rows (225 of 719): those samples
    /// get a random orbit plane.
    std::optional<double> pole_lon_ecl_deg;
    std::optional<double> pole_lat_ecl_deg;
    int weight = 1;
};

/// One row of gaiadr4.astrometric_satellite_phys_model.
struct SatelliteModel : SatelliteModelPole {
    std::optional<SeparationInterval> interval1;
    std::optional<SeparationInterval> interval2;
    double min_rel_separation = 0.0;
    double max_rel_separation = 0.0;
    std::optional<double> size_ratio1;  ///< k1 = R_sat / R_primary
    std::optional<double> size_ratio2;  ///< k2
};

/// Geometry of the event, as the occultation search computes it.
struct EventGeometry {
    Eigen::Vector3d star_direction_icrf;  ///< unit vector to the star
    Eigen::Vector2d
        shadow_velocity_xi_eta;  ///< any units; only the direction is used
    double primary_radius_km = 0.0;
};

struct RegionOptions {
    int sample_count = 200000;
    double isotropic_fraction =
        0.25;  ///< share of orbits not in the equatorial plane
    /// Multiplies the DR4 Monte Carlo sigma of the separation. On (4337)
    /// Arecibo the DR4 intervals (7.85 +/- 1.32 and 8.45 +/- 1.58 radii)
    /// sit 2.4 sigma above the separation from occultations (46.8 km = 4.74
    /// radii, Liu et al. 2024): widening is how the band is kept honest.
    double separation_sigma_scale = 1.0;
    std::uint64_t seed = 20261206;
    /// 1-sigma cross-track uncertainty of the primary's own path [km], added
    /// to every sample: the band is relative to the PREDICTED central line.
    double primary_path_sigma_km = 0.0;
};

/// One sample of the satellite offset from the primary in the fundamental
/// plane.
struct OffsetSample {
    double xi_km = 0.0;           ///< towards east
    double eta_km = 0.0;          ///< towards north
    double cross_track_km = 0.0;  ///< perpendicular to the shadow motion
    double satellite_radius_km = 0.0;
    double orbit_radius_km = 0.0;  ///< drawn separation, before projection
    int interval_index =
        1;  ///< DR4 interval drawn: 1 or 2 (two size solutions)
};

struct RegionSummary {
    double cross_track_68_km =
        0.0;  ///< |cross-track| containing 68% of samples
    double cross_track_95_km = 0.0;
    double cross_track_max_km = 0.0;
    double radial_68_km = 0.0;  ///< distance from the primary centre
    double radial_95_km = 0.0;
    double satellite_radius_median_km = 0.0;
};

/// A recommended chord, as offset from the primary's central line.
struct StationSlot {
    double cross_track_km = 0.0;
    double probability = 0.0;  ///< samples covered by this chord alone
    double cumulative_probability =
        0.0;  ///< covered by this and the previous chords
};

/// Reads the CSV of gaiadr4.astrometric_satellite_phys_model (TAP output),
/// columns addressed by name. Empty fields are absent values.
[[nodiscard]] std::vector<SatelliteModel> read_satellite_models_csv(
    const std::string& path);

/// Unit vector of an ecliptic J2000 direction, rotated to ICRF.
[[nodiscard]] Eigen::Vector3d ecliptic_direction_to_icrf(double lon_deg,
                                                         double lat_deg);

/// Monte Carlo cloud of satellite offsets for all the models of one candidate,
/// each model weighted by its DR4 `weight`.
[[nodiscard]] std::vector<OffsetSample> sample_satellite_offsets(
    const std::vector<SatelliteModel>& models, const EventGeometry& event,
    const RegionOptions& options);

[[nodiscard]] RegionSummary summarize_region(
    const std::vector<OffsetSample>& samples);

/// The samples of one DR4 interval only (1 or 2). DR4's size solution is
/// two-valued: a small satellite far out, or a large one closer in.
[[nodiscard]] std::vector<OffsetSample> samples_of_interval(
    const std::vector<OffsetSample>& samples, int interval_index);

/// Chord length at least @p minimum_chord_km (Fresnel scale, exposure x shadow
/// speed): the width of the band across which a chord of the satellite is
/// long enough to be detected.
[[nodiscard]] double effective_chord_width_km(double satellite_radius_km,
                                              double minimum_chord_km);

/// Greedy placement of @p station_count chords of width @p chord_width_km that
/// cover the largest share of the cross-track samples.
[[nodiscard]] std::vector<StationSlot> recommend_stations(
    const std::vector<OffsetSample>& samples, int station_count,
    double chord_width_km);

}  // namespace astdyn::astrometry::satellite

#endif  // ASTDYN_ASTROMETRY_SATELLITE_SEARCH_REGION_HPP

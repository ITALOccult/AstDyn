/**
 * @file StationPlan.hpp
 * @brief Where to put observing stations to make the wanted chords most likely.
 *
 * Only one coordinate decides whether a station records an event: its offset
 * across the shadow track. The path uncertainty, the sizes and the place of a
 * satellite are described by a set of equally likely scenarios; a station
 * records a body when the body's chord at its offset is long enough and the
 * sky is clear. For each scenario the numbers of chords of the two bodies
 * have an exact joint distribution, so a plan is judged by its probability of
 * reaching a goal: "at least k chords of the primary AND m of the satellite".
 *
 * Offsets are in km on the fundamental plane from the PREDICTED central line
 * of the primary, positive to the left of the shadow motion (as in
 * SatelliteSearchRegion).
 */
#ifndef ASTDYN_ASTROMETRY_STATION_PLAN_HPP
#define ASTDYN_ASTROMETRY_STATION_PLAN_HPP

#include "astdyn/astrometry/StationPlanConstants.hpp"

#include <cstdint>
#include <vector>

namespace astdyn::astrometry::stations {

/// Gaussian knowledge of one body: offset across the track and diameter.
struct BodyKnowledge {
    double offset_km = 0.0;
    double offset_sigma_km = 0.0;
    double diameter_km = 0.0;
    double diameter_sigma_km = 0.0;
};

/// Strip across the track where a body gives a usable chord. Empty when the
/// half width is not positive.
struct ChordStrip {
    double centre_km = 0.0;
    double half_width_km = 0.0;
};

/// One possible state of the system; without a satellite its strip is empty.
struct Scenario {
    ChordStrip primary;
    ChordStrip satellite;
};

/// Draws of a satellite: offset from the PRIMARY across the track, and radius.
struct SatelliteDraw {
    double offset_km = 0.0;
    double radius_km = 0.0;
};

struct ScenarioOptions {
    int scenario_count = DEFAULT_SCENARIO_COUNT;
    std::uint64_t seed = DEFAULT_SEED;
    double minimum_chord_km = 0.0;  ///< shortest chord that can be timed
};

/// The chords wanted: both numbers must be reached.
struct ChordGoal {
    int primary = 1;
    int satellite = 0;
};

/// A station already decided, or one being placed.
struct Station {
    double cross_track_km = 0.0;
    double success_probability = 1.0;  ///< clear sky and working equipment
};

struct PlanOptions {
    ChordGoal goal;
    int mobile_count = 1;  ///< stations to place
    double success_probability = 1.0;
    /// Two stations closer than this record the same chord twice, so a mobile
    /// station is never placed nearer to another station.
    double minimum_separation_km = 1.0;
};

struct StationPlan {
    std::vector<Station> mobile;  ///< ordered across the track
    double goal_probability = 0.0;
};

/// Independent draws of the offset and radius of a satellite; its
/// `offset_km` is measured from the primary.
[[nodiscard]] std::vector<SatelliteDraw> draw_satellite(
    const BodyKnowledge& satellite, const ScenarioOptions& options);

/// Scenarios of the primary, with the satellite's draws attached to it in
/// turn. The satellite moves with the primary: an error of the path moves
/// both. No satellite when @p satellite_draws is empty.
[[nodiscard]] std::vector<Scenario> draw_scenarios(
    const BodyKnowledge& primary,
    const std::vector<SatelliteDraw>& satellite_draws,
    const ScenarioOptions& options);

/// Probability that @p stations together reach @p goal.
[[nodiscard]] double goal_probability(const std::vector<Scenario>& scenarios,
                                      const std::vector<Station>& stations,
                                      const ChordGoal& goal);

/// Places the mobile stations, given the @p fixed ones: greedy start, then
/// one station moved at a time, and all together, until no move helps. The
/// result is a local optimum; the tests compare it with an exhaustive search.
/// @throws std::invalid_argument when the options make no sense.
[[nodiscard]] StationPlan plan_stations(const std::vector<Scenario>& scenarios,
                                        const std::vector<Station>& fixed,
                                        const PlanOptions& options);

}  // namespace astdyn::astrometry::stations

#endif  // ASTDYN_ASTROMETRY_STATION_PLAN_HPP

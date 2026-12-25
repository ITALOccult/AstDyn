/**
 * @file StationScenarios.cpp
 * @brief Random states of the primary and its satellite across the track.
 */
#include "astdyn/astrometry/SatelliteSearchRegion.hpp"
#include "astdyn/astrometry/StationPlan.hpp"

#include <algorithm>
#include <random>

namespace astdyn::astrometry::stations {

namespace {

/// A normal draw; the mean itself when the sigma is zero, which
/// std::normal_distribution does not accept.
double normal_draw(double mean, double sigma, std::mt19937_64& rng) {
    if (sigma <= 0.0) return mean;
    return std::normal_distribution<double>(mean, sigma)(rng);
}

SatelliteDraw draw_body(const BodyKnowledge& body, std::mt19937_64& rng) {
    const double offset_km =
        normal_draw(body.offset_km, body.offset_sigma_km, rng);
    const double diameter_km =
        normal_draw(body.diameter_km, body.diameter_sigma_km, rng);
    return {offset_km, std::max(diameter_km, 0.0) / 2.0};
}

ChordStrip chord_strip(double centre_km, double radius_km,
                       double minimum_chord_km) {
    const double width_km =
        satellite::effective_chord_width_km(radius_km, minimum_chord_km);
    return {centre_km, width_km / 2.0};
}

/// Strip of the satellite drawn at @p draw from a primary at
/// @p primary_offset_km.
auto satellite_strip(double primary_offset_km, const SatelliteDraw& draw,
                     double minimum_chord_km) {
    return chord_strip(primary_offset_km + draw.offset_km, draw.radius_km,
                       minimum_chord_km);
}

}  // namespace

std::vector<SatelliteDraw> draw_satellite(const BodyKnowledge& satellite,
                                          const ScenarioOptions& options) {
    // One past the seed: the primary's stream must not repeat the satellite's.
    std::mt19937_64 rng(options.seed + 1);
    std::vector<SatelliteDraw> draws;
    for (int i = 0; i < options.scenario_count; ++i)
        draws.push_back(draw_body(satellite, rng));
    return draws;
}

std::vector<Scenario> draw_scenarios(
    const BodyKnowledge& primary,
    const std::vector<SatelliteDraw>& satellite_draws,
    const ScenarioOptions& options) {
    std::mt19937_64 rng(options.seed);
    std::vector<Scenario> scenarios(
        static_cast<std::size_t>(std::max(options.scenario_count, 0)));
    for (std::size_t i = 0; i < scenarios.size(); ++i) {
        const SatelliteDraw body = draw_body(primary, rng);
        scenarios[i].primary = chord_strip(body.offset_km, body.radius_km,
                                           options.minimum_chord_km);
        if (satellite_draws.empty()) continue;
        scenarios[i].satellite = satellite_strip(
            body.offset_km, satellite_draws[i % satellite_draws.size()],
            options.minimum_chord_km);
    }
    return scenarios;
}

}  // namespace astdyn::astrometry::stations

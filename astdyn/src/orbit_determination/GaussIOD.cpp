/**
 * @file GaussIOD.cpp
 * @brief Implementation of Gauss IOD method
 * @author ITALOccult AstDyn Team
 * @date 2025-11-25
 */

#include "astdyn/orbit_determination/GaussIOD.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

#include "GaussIODConstants.hpp"
#include "GaussIODGeometry.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::orbit_determination {

using gauss_iod::ObserverPosition;
using Observation = observations::OpticalObservation;

namespace {

void print_state(const physics::CartesianStateTyped<core::GCRF>& state) {
    std::cout << "\nCartesian State:\n";
    std::cout << "  r = [" << state.position.x_si() << ", "
              << state.position.y_si() << ", " << state.position.z_si()
              << "] m\n";
    std::cout << "  v = [" << state.velocity.x_si() << ", "
              << state.velocity.y_si() << ", " << state.velocity.z_si()
              << "] m/s\n";
}

void print_observers(
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& observers) {
    constexpr double M_PER_AU = gauss_iod::DEBUG_METERS_PER_AU;
    for (int i = 0; i < IOD_OBSERVATIONS; ++i) {
        const auto& R = observers[i];
        std::cout << "  [DEBUG] R" << i + 1 << ": " << R.x_si() / M_PER_AU
                  << ", " << R.y_si() / M_PER_AU << ", " << R.z_si() / M_PER_AU
                  << " AU" << "\n";
    }
}

void print_lines_of_sight(const gauss_iod::GaussGeometry& geometry) {
    for (int i = 0; i < IOD_OBSERVATIONS; ++i)
        std::cout << "  [DEBUG] L" << i + 1 << ": "
                  << geometry.los[i].transpose() << "\n";
}

/// Object positions: observer plus slant range along the line of sight.
std::array<ObserverPosition, IOD_OBSERVATIONS> object_positions(
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& observers,
    const gauss_iod::GaussGeometry& geometry,
    const gauss_iod::SlantRanges& ranges) {
    std::array<ObserverPosition, IOD_OBSERVATIONS> radius;
    for (int i = 0; i < IOD_OBSERVATIONS; ++i) {
        const double d = ranges.rho[i].to_m();
        const Eigen::Vector3d& los = geometry.los[i];
        radius[i] = observers[i] + ObserverPosition::from_si(
                                       los.x() * d, los.y() * d, los.z() * d);
    }
    return radius;
}

}  // namespace

void GaussIODResult::print_summary() const {
    std::cout << "\n=== Gauss IOD Result ===\n";
    std::cout << "Success: " << (success ? "Yes" : "No") << "\n";
    if (!success) {
        std::cout << "Error: " << error_message << "\n";
        return;
    }
    std::cout << "Epoch: MJD " << epoch.mjd() << "\n";
    std::cout << "Observations used: #" << obs_index_1 << ", #" << obs_index_2
              << ", #" << obs_index_3 << "\n";
    std::cout << "Iterations: " << iterations << "\n";
    std::cout << "Slant ranges: " << slant_range_1.to_au() << ", "
              << slant_range_2.to_au() << ", " << slant_range_3.to_au()
              << " AU\n";
    print_state(state);
}

GaussIOD::GaussIOD(std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem,
                   const GaussIODSettings& settings)
    : settings_(settings), ephemeris_(ephem) {}

GaussIODResult GaussIOD::compute(const std::vector<Observation>& observations) {
    GaussIODResult result;
    if (observations.size() < IOD_OBSERVATIONS) {
        result.error_message = "At least 3 observations required";
        return result;
    }
    auto selection = select_observations(observations);
    if (!selection) {
        result.error_message = "Could not select suitable observations";
        return result;
    }
    auto [idx1, idx2, idx3] = *selection;
    result = compute_from_three(observations[idx1], observations[idx2],
                                observations[idx3]);
    result.obs_index_1 = idx1;
    result.obs_index_2 = idx2;
    result.obs_index_3 = idx3;
    return result;
}

// BUG-4: a default PlanetaryEphemeris() has no data loaded, so it gives
// garbage Earth positions: a valid ephemeris must come from the constructor.
ObserverPosition GaussIOD::observer_position(const Observation& obs) const {
    if (!ephemeris_)
        throw std::runtime_error(
            "GaussIOD: a valid ephemeris is required — set it via the "
            "constructor");
    return topocentric_position(obs);
}

// Apply topocentric correction: add the observatory displacement from
// Earth's center to the observer position. Without this, the IOD uses the
// geocenter (~6371 km error), which causes ~100 arcsec angular errors for
// close-approach NEOs.
ObserverPosition GaussIOD::topocentric_position(const Observation& obs) const {
    const auto t_tdb = astdyn::time::to_tdb(obs.time);
    ObserverPosition R =
        ephemeris_->getState(ephemeris::CelestialBody::EARTH, t_tdb).position;
    const auto& obs_db = observations::ObservatoryDatabase::getInstance();
    if (auto info = obs_db.getObservatory(obs.observatory_code)) {
        auto topo = info->getPositionGCRF(obs.time);
        R = R +
            ObserverPosition::from_si(topo.x_si(), topo.y_si(), topo.z_si());
    }
    return R;
}

gauss_iod::GaussGeometry GaussIOD::geometry_of(
    const std::array<const Observation*, IOD_OBSERVATIONS>& obs,
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& observers) const {
    gauss_iod::GaussGeometry geometry{(obs[0]->time - obs[1]->time).to_days(),
                                      (obs[2]->time - obs[1]->time).to_days(),
                                      {},
                                      {}};
    for (int i = 0; i < IOD_OBSERVATIONS; ++i) {
        geometry.los[i] = compute_line_of_sight(obs[i]->ra, obs[i]->dec);
        geometry.observer_au[i] =
            observers[i].to_eigen_si() / gauss_iod::METERS_PER_AU;
    }
    return geometry;
}

GaussIODResult GaussIOD::compute_from_three(const Observation& obs1,
                                            const Observation& obs2,
                                            const Observation& obs3) {
    GaussIODResult result;
    result.epoch = astdyn::time::to_tdb(obs2.time);
    const ObserverTriple observers{observer_position(obs1),
                                   observer_position(obs2),
                                   observer_position(obs3)};
    const auto geometry = geometry_of({&obs1, &obs2, &obs3}, observers);
    if (settings_.verbose) {
        print_observers(observers);
        print_lines_of_sight(geometry);
    }
    const auto ranges = gauss_iod::solve_slant_ranges(geometry, settings_);
    if (!ranges) {
        result.error_message = "Slant range solution did not converge";
        return result;
    }
    fill_solution(result, geometry, observers, *ranges);
    return result;
}

void GaussIOD::fill_solution(
    GaussIODResult& result, const gauss_iod::GaussGeometry& geometry,
    const std::array<ObserverPosition, IOD_OBSERVATIONS>& observers,
    const gauss_iod::SlantRanges& ranges) const {
    result.slant_range_1 = ranges.rho[0];
    result.slant_range_2 = ranges.rho[1];
    result.slant_range_3 = ranges.rho[2];
    result.iterations = ranges.iterations;
    result.state =
        gauss_iod::middle_state(object_positions(observers, geometry, ranges),
                                geometry, settings_, result.epoch);
    result.success = true;
}

// Middle observation closest to the centre of [i, k], at least
// min_separation from both ends.
std::optional<int> GaussIOD::middle_observation(
    const std::vector<Observation>& observations, int i, int k) const {
    const double total_arc =
        observations[k].time.mjd() - observations[i].time.mjd();
    std::optional<int> j_best;
    double min_diff = gauss_iod::NO_CENTRE_DISTANCE_DAYS;
    for (int j = i + 1; j < k; ++j) {
        time::TimeDuration sep1 = observations[j].time - observations[i].time;
        time::TimeDuration sep2 = observations[k].time - observations[j].time;
        if (sep1 < settings_.min_separation || sep2 < settings_.min_separation)
            continue;
        double diff = std::abs(sep1.to_days() - total_arc / 2.0);
        if (diff < min_diff) {
            min_diff = diff;
            j_best = j;
        }
    }
    return j_best;
}

// For Gauss IOD, total arc > 30-60 days usually fails due to Taylor series
// divergence. Optimal arc is 5-20 days for most LEOS/NEOs. The first
// triplet that fits the constraints wins.
std::optional<std::array<int, IOD_OBSERVATIONS>> GaussIOD::select_observations(
    const std::vector<Observation>& observations) {
    int n = observations.size();
    for (int i = 0; i < n - 2; ++i) {
        for (int k = i + 2; k < n; ++k) {
            double total_arc =
                observations[k].time.mjd() - observations[i].time.mjd();
            if (total_arc < 2.0 * settings_.min_separation.to_days() ||
                total_arc > settings_.max_separation.to_days())
                continue;
            if (const auto j = middle_observation(observations, i, k))
                return std::array<int, IOD_OBSERVATIONS>{i, *j, k};
        }
    }
    return std::nullopt;
}

Eigen::Vector3d GaussIOD::compute_line_of_sight(
    astrometry::RightAscension ra, astrometry::Declination dec) const {
    double r = ra.to_rad();
    double d = dec.to_rad();
    return Eigen::Vector3d(std::cos(d) * std::cos(r), std::cos(d) * std::sin(r),
                           std::sin(d));
}

}  // namespace astdyn::orbit_determination

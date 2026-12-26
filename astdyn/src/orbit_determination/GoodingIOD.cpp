/**
 * @file GoodingIOD.cpp
 * @brief Gooding's method for Initial Orbit Determination.
 */

#include "astdyn/orbit_determination/GoodingIOD.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

#include "GoodingIODConstants.hpp"
#include "GoodingSolver.hpp"
#include "IODObserver.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::orbit_determination {

using gooding_iod::GoodingGeometry;
using Observation = observations::OpticalObservation;

namespace {

GoodingGeometry geometry_of(
    const ephemeris::PlanetaryEphemeris& ephemeris,
    const std::array<const Observation*, IOD_OBSERVATIONS>& obs) {
    const time::EpochTDB t1 = time::to_tdb(obs[0]->time);
    const time::EpochTDB t2 = time::to_tdb(obs[1]->time);
    const time::EpochTDB t3 = time::to_tdb(obs[2]->time);
    GoodingGeometry geometry{t1, t3 - t1, (t2 - t1).to_days(), {}, {}};
    for (int i = 0; i < IOD_OBSERVATIONS; ++i) {
        geometry.los[i] = iod::line_of_sight(obs[i]->ra, obs[i]->dec);
        geometry.observers[i] = iod::observer_position(ephemeris, *obs[i]);
    }
    return geometry;
}

void print_geometry(const GoodingGeometry& geometry) {
    constexpr double M_PER_AU = gooding_iod::DEBUG_METERS_PER_AU;
    for (int i = 0; i < IOD_OBSERVATIONS; ++i) {
        const auto& R = geometry.observers[i];
        std::cout << "  [DEBUG] R" << i + 1 << ": " << R.x_si() / M_PER_AU
                  << ", " << R.y_si() / M_PER_AU << ", " << R.z_si() / M_PER_AU
                  << " AU" << "\n";
    }
    for (int i = 0; i < IOD_OBSERVATIONS; ++i)
        std::cout << "  [DEBUG] L" << i + 1 << ": "
                  << geometry.los[i].transpose() << "\n";
}

GoodingIODResult::Solution solution_of(const gooding_iod::GoodingSolver& solver,
                                       const GoodingGeometry& geometry,
                                       gooding_iod::RangePair rho) {
    GoodingIODResult::Solution sol;
    sol.state = solver.state_at_t1(rho);
    sol.epoch = geometry.t1;
    sol.rho1 = physics::Distance::from_au(rho.rho1_au);
    sol.rho3 = physics::Distance::from_au(rho.rho3_au);
    sol.rho2 = solver.middle_range(sol.rho1, sol.state);
    sol.rms_error = astrometry::Angle::from_rad(0.0);
    return sol;
}

// Equal-range starts ordered by distance from the mean of the guess.
std::vector<gooding_iod::RangePair> fallback_starts(
    gooding_iod::RangePair guess) {
    const double mean_au = (guess.rho1_au + guess.rho3_au) / 2.0;
    std::vector<double> ranges(gooding_iod::FALLBACK_RANGES_AU.begin(),
                               gooding_iod::FALLBACK_RANGES_AU.end());
    std::stable_sort(ranges.begin(), ranges.end(), [mean_au](double a,
                                                             double b) {
        return std::abs(a - mean_au) < std::abs(b - mean_au);
    });
    std::vector<gooding_iod::RangePair> starts;
    for (double range_au : ranges) starts.push_back({range_au, range_au});
    return starts;
}

// The guess first, then the fallback starts until one converges.
std::optional<gooding_iod::RangePair> converged_ranges(
    const gooding_iod::GoodingSolver& solver, gooding_iod::RangePair guess) {
    if (const auto rho = solver.converged(guess)) return rho;
    for (const auto start : fallback_starts(guess))
        if (const auto rho = solver.converged(start)) return rho;
    return std::nullopt;
}

template <typename Solution>
GoodingIODResult solved_result(const Solution& solution) {
    GoodingIODResult result;
    result.success = true;
    result.solutions.push_back(solution);
    return result;
}

GoodingIODResult failed_result() {
    GoodingIODResult result;
    result.error_message = "Gooding method failed to converge.";
    return result;
}

}  // namespace

GoodingIOD::GoodingIOD(std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem,
                       const Settings& settings)
    : settings_(settings), ephem_(ephem) {}

GoodingIODResult GoodingIOD::compute(const Observation& obs1,
                                     const Observation& obs2,
                                     const Observation& obs3,
                                     const GoodingRangeGuess& guess) {
    const auto geometry = geometry_of(*ephem_, {&obs1, &obs2, &obs3});
    if (settings_.verbose) print_geometry(geometry);
    const gooding_iod::GoodingSolver solver(geometry, settings_);
    const auto rho =
        converged_ranges(solver, {guess.rho1.to_au(), guess.rho3.to_au()});
    if (!rho) return failed_result();
    return solved_result(solution_of(solver, geometry, *rho));
}

}  // namespace astdyn::orbit_determination

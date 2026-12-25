/**
 * @file AstDynEngineOrbit.cpp
 * @brief AstDynEngine: observations, initial orbit and propagation.
 */
#include "astdyn/AstDynEngine.hpp"

#include "astdyn/AstDynEngineDefaults.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/orbit_determination/GaussIOD.hpp"

#include <fstream>
#include <stdexcept>

namespace astdyn {

namespace {

/// Observations come in two dialects, MPC 80 columns and OrbFit .rwo, with
/// incompatible column offsets; the extension alone is not enough (files
/// from mirrors sometimes have none).
bool looks_like_rwo(const std::string& filename) {
    if (filename.ends_with(".rwo")) return true;
    std::ifstream file(filename);
    std::string line;
    for (int i = 0; i < engine_defaults::RWO_HEADER_PROBE_LINES &&
                    std::getline(file, line);
         ++i) {
        if (line.rfind("version", 0) == 0 ||
            line.find("END_OF_HEADER") != std::string::npos) {
            return true;
        }
    }
    return false;
}

/// GCRF state converted to ECLIPJ2000.
physics::CartesianStateTyped<core::ECLIPJ2000> ecliptic_state(
    const physics::CartesianStateTyped<core::GCRF>& s) {
    using coordinates::ReferenceFrame;
    auto pos_e = ReferenceFrame::transform_pos<core::GCRF, core::ECLIPJ2000>(
        s.position, s.epoch);
    auto vel_e = ReferenceFrame::transform_vel<core::GCRF, core::ECLIPJ2000>(
        s.position, s.velocity, s.epoch);
    return {s.epoch, pos_e, vel_e, s.gm};
}

/// ECLIPJ2000 state converted to GCRF.
physics::CartesianStateTyped<core::GCRF> equatorial_state(
    const physics::CartesianStateTyped<core::ECLIPJ2000>& s) {
    using coordinates::ReferenceFrame;
    auto p_g = ReferenceFrame::transform_pos<core::ECLIPJ2000, core::GCRF>(
        s.position, s.epoch);
    auto v_g = ReferenceFrame::transform_vel<core::ECLIPJ2000, core::GCRF>(
        s.position, s.velocity, s.epoch);
    return {s.epoch, p_g, v_g, s.gm};
}

/// Epochs from @p start to @p end, every @p step_days.
static std::vector<time::EpochTDB> regular_epochs(time::EpochTDB start,
                                                  time::EpochTDB end,
                                                  double step_days) {
    std::vector<time::EpochTDB> epochs;
    for (time::EpochTDB t = start; t <= end;
         t += time::TimeDuration::from_days(step_days))
        epochs.push_back(t);
    return epochs;
}

}  // namespace

int EngineFitInputs::load_observations(const std::string& filename) {
    const int count = looks_like_rwo(filename)
                          ? obs_context_.load_rwo(filename)
                          : obs_context_.load_mpc(filename);
    auto all = obs_context_.observations();
    const auto gaia =
        gaia_fpr::merge(filename, config_, all, gaia_fpr_provider_);
    if (gaia.added_count > 0) {
        obs_context_.clear();
        for (const auto& observation : all) obs_context_.add(observation);
    }
    obs_context_.sort_by_time();
    return count + static_cast<int>(gaia.added_count) -
           static_cast<int>(gaia.replaced_count);
}

void EngineObservations::add_observation(
    const observations::OpticalObservation& obs) {
    obs_context_.add(obs);
}

void EngineOrbit::set_initial_orbit_ecl(
    const physics::KeplerianStateTyped<core::ECLIPJ2000>& elements) {
    current_orbit_ = elements;
    has_orbit_ = true;
}

physics::KeplerianStateTyped<core::ECLIPJ2000>
EngineFit::initial_orbit_determination() {
    if (obs_context_.observations().size() < IOD_OBSERVATIONS)
        throw std::runtime_error("Insufficient observations for IOD (need 3)");
    orbit_determination::GaussIOD iod(ephemeris_);
    auto iod_res = iod.compute(obs_context_.observations());
    if (!iod_res.success)
        throw std::runtime_error("IOD failed: " + iod_res.error_message);
    current_orbit_ = propagation::cartesian_to_keplerian<core::ECLIPJ2000>(
        ecliptic_state(iod_res.state));
    has_orbit_ = true;
    return current_orbit_;
}

std::vector<physics::CartesianStateTyped<core::GCRF>>
EngineQueries::compute_ephemeris(time::EpochTDB start_time,
                                 time::EpochTDB end_time, double step_days) {
    if (!has_orbit_) throw std::runtime_error("No orbit available");
    auto res_ecl = propagator_->propagate_ephemeris(
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_),
        regular_epochs(start_time, end_time, step_days));
    std::vector<physics::CartesianStateTyped<core::GCRF>> res_gcrf;
    res_gcrf.reserve(res_ecl.size());
    for (const auto& s : res_ecl) res_gcrf.push_back(equatorial_state(s));
    return res_gcrf;
}

physics::KeplerianStateTyped<core::ECLIPJ2000> EngineQueries::propagate_to(
    time::EpochTDB target_time) {
    if (!has_orbit_) throw std::runtime_error("No orbit available");
    auto cart0 =
        propagation::keplerian_to_cartesian<core::ECLIPJ2000>(current_orbit_);
    auto cart_f = propagator_->propagate_cartesian(cart0, target_time);
    return propagation::cartesian_to_keplerian<core::ECLIPJ2000>(cart_f);
}

}  // namespace astdyn

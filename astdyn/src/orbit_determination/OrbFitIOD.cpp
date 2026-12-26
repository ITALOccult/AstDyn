#include "astdyn/orbit_determination/OrbFitIOD.hpp"
#include "astdyn/orbfit/iod.h"
#include "astdyn/orbfit/observations.h"
#include "astdyn/math/frame_algebra.hpp"
#include "astdyn/core/frame_tags.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/time/TimeScale.hpp"
#include <iostream>
#include <algorithm>

#include "astdyn/ephemeris/PlanetaryEphemeris.hpp"
#include "astdyn/observations/ObservatoryDatabase.hpp"

namespace astdyn::orbit_determination {

OrbFitIOD::OrbFitIOD(std::shared_ptr<ephemeris::PlanetaryEphemeris> ephem,
                     const GaussIODSettings& settings)
    : settings_(settings), ephemeris_(ephem) {}

namespace {

using EphemerisPtr = std::shared_ptr<ephemeris::PlanetaryEphemeris>;

/// Heliocentric GCRF position of the observer of @p o at @p t_tdb.
math::Vector3<core::GCRF, physics::Distance> observer_position_gcrf(
    const observations::OpticalObservation& o, const EphemerisPtr& ephemeris,
    time::EpochTDB t_tdb) {
    auto actual_ephem = ephemeris
                            ? ephemeris
                            : std::make_shared<ephemeris::PlanetaryEphemeris>();
    math::Vector3<core::GCRF, physics::Distance> R =
        actual_ephem->getState(ephemeris::CelestialBody::EARTH, t_tdb).position;
    if (auto info =
            observations::ObservatoryDatabase::getInstance().getObservatory(
                o.observatory_code)) {
        auto topo = info->getPositionGCRF(o.time);
        R = R + math::Vector3<core::GCRF, physics::Distance>::from_si(
                    topo.x_si(), topo.y_si(), topo.z_si());
    }
    return R;
}

/// Observer position (Earth + station) in heliocentric ecliptic AU.
orbfit::Vec3 observer_position_au(const observations::OpticalObservation& o,
                                  const EphemerisPtr& ephemeris) {
    // UTC taken as TDB: good enough for an initial orbit.
    auto t_tdb = astdyn::time::EpochTDB::from_mjd(o.time.mjd());
    const auto R = observer_position_gcrf(o, ephemeris, t_tdb);
    auto dummy_state = physics::CartesianStateTyped<core::GCRF>::from_si(
        t_tdb, {R.x_si(), R.y_si(), R.z_si(), 0.0, 0.0, 0.0});
    auto r_eclip = dummy_state.cast_frame<core::ECLIPJ2000>().position;
    const double au_m = constants::AU * constants::METERS_PER_KM;
    return orbfit::Vec3(r_eclip.x_si() / au_m, r_eclip.y_si() / au_m,
                        r_eclip.z_si() / au_m);
}

orbfit::Observation to_orbfit(const observations::OpticalObservation& o,
                              const EphemerisPtr& ephemeris) {
    orbfit::Observation out;
    out.t_obs = time::mjd_to_jd(o.time.mjd());
    out.ra = o.ra.to_rad();
    out.dec = o.dec.to_rad();
    out.sigma_ra = o.sigma_ra.to_rad();
    out.sigma_dec = o.sigma_dec.to_rad();
    out.station_code = o.observatory_code;
    out.obs_pos = observer_position_au(o, ephemeris);
    return out;
}

void print_observation(int number, const orbfit::Observation& o) {
    std::cout << "[OrbFitIOD Debug] Obs " << number
              << " MJD: " << time::jd_to_mjd(o.t_obs) << " Pos: " << o.obs_pos.x
              << " " << o.obs_pos.y << " " << o.obs_pos.z << "\n";
}

/// Fills @p result from the OrbFit solution (heliocentric ECLIPJ2000).
void store_solution(const orbfit::GaussSolution& sol,
                    const std::array<orbfit::Observation, IOD_OBSERVATIONS>& o,
                    GaussIODResult& result) {
    orbfit::StateVector sv =
        orbfit::elements_to_state(sol.elements, sol.elements.epoch);

    auto epoch = time::EpochTDB::from_mjd(time::jd_to_mjd(sol.elements.epoch));
    Eigen::VectorXd y(STATE_SIZE);
    y << sv.pos.x, sv.pos.y, sv.pos.z, sv.vel.x, sv.vel.y, sv.vel.z;
    auto state_eclip =
        physics::CartesianStateTyped<core::ECLIPJ2000>::from_au_aud(epoch, y);

    result.state = state_eclip.cast_frame<core::GCRF>();
    result.epoch = epoch;
    // OrbFit does not return the slant ranges: recomputed from the state.
    result.slant_range_1 =
        physics::Distance::from_au((sv.pos - o[0].obs_pos).norm());
    result.slant_range_2 =
        physics::Distance::from_au((sv.pos - o[1].obs_pos).norm());
    result.slant_range_3 =
        physics::Distance::from_au((sv.pos - o[2].obs_pos).norm());
    result.iterations = 1;
}

/// Laplace for arcs shorter than two days, Gauss otherwise.
orbfit::GaussSolution solve_iod(
    const std::array<orbfit::Observation, IOD_OBSERVATIONS>& o,
    double arc_days) {
    if (std::abs(arc_days) < 2.0) return orbfit::laplace_iod(o[0], o[1], o[2]);
    return orbfit::gauss_iod(o[0], o[1], o[2]);
}

}  // namespace

std::optional<std::array<int, IOD_OBSERVATIONS>> OrbFitIOD::select_observations(
    const std::vector<observations::OpticalObservation>& observations) const {
    if (observations.size() < IOD_OBSERVATIONS) return std::nullopt;

    int n = observations.size();
    return std::array<int, IOD_OBSERVATIONS>{0, n / 2, n - 1};
}

GaussIODResult OrbFitIOD::compute_from_three(
    const observations::OpticalObservation& obs1,
    const observations::OpticalObservation& obs2,
    const observations::OpticalObservation& obs3) {
    const std::array<orbfit::Observation, IOD_OBSERVATIONS> o{
        to_orbfit(obs1, ephemeris_), to_orbfit(obs2, ephemeris_),
        to_orbfit(obs3, ephemeris_)};

    if (settings_.verbose)
        for (int k = 0; k < IOD_OBSERVATIONS; ++k)
            print_observation(k + 1, o[k]);

    GaussIODResult result;
    try {
        orbfit::GaussSolution sol =
            solve_iod(o, (obs3.time - obs1.time).to_days());
        result.success = sol.converged;
        store_solution(sol, o, result);
    } catch (const std::exception& e) {
        result.success = false;
        result.error_message = e.what();
    }
    return result;
}

GaussIODResult OrbFitIOD::compute(
    const std::vector<observations::OpticalObservation>& observations) {
    auto maybe_indices = select_observations(observations);
    if (!maybe_indices) {
        GaussIODResult res;
        res.success = false;
        res.error_message = "Not enough observations";
        return res;
    }

    auto indices = *maybe_indices;
    auto res =
        compute_from_three(observations[indices[0]], observations[indices[1]],
                           observations[indices[2]]);
    res.obs_index_1 = indices[0];
    res.obs_index_2 = indices[1];
    res.obs_index_3 = indices[2];
    return res;
}

}  // namespace astdyn::orbit_determination

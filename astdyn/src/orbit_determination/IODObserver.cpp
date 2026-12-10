#include "IODObserver.hpp"

#include <cmath>

#include "astdyn/observations/ObservatoryDatabase.hpp"
#include "astdyn/time/TimeScale.hpp"

namespace astdyn::orbit_determination::iod {

// Without the topocentric correction the IOD uses the geocentre (~6371 km
// error), which causes ~100 arcsec angular errors for close-approach NEOs.
ObserverPosition observer_position(
    const ephemeris::PlanetaryEphemeris& ephemeris,
    const observations::OpticalObservation& obs) {
    const auto t_tdb = time::to_tdb(obs.time);
    ObserverPosition R =
        ephemeris.getState(ephemeris::CelestialBody::EARTH, t_tdb).position;
    const auto& obs_db = observations::ObservatoryDatabase::getInstance();
    if (auto info = obs_db.getObservatory(obs.observatory_code)) {
        auto topo = info->getPositionGCRF(obs.time);
        R = R +
            ObserverPosition::from_si(topo.x_si(), topo.y_si(), topo.z_si());
    }
    return R;
}

Eigen::Vector3d line_of_sight(astrometry::RightAscension ra,
                              astrometry::Declination dec) {
    double r = ra.to_rad();
    double d = dec.to_rad();
    return Eigen::Vector3d(std::cos(d) * std::cos(r), std::cos(d) * std::sin(r),
                           std::sin(d));
}

}  // namespace astdyn::orbit_determination::iod

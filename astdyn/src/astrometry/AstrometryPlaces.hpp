#pragma once
/// Observer positions and apparent-place corrections of the astrometric
/// reduction.

#include <Eigen/Dense>
#include <memory>

#include "astdyn/astrometry/Astrometry.hpp"

namespace astdyn::astrometry::places {

/// Barycentric Earth and Sun positions and the observatory offset [m],
/// GCRF.
struct ObserverPlace {
    Eigen::Vector3d earth_bary;
    Eigen::Vector3d sun_bary;
    Eigen::Vector3d observatory_gcrf;
};

/// Earth and Sun at t_obs plus the observatory offset.
ObserverPlace observer_place(ephemeris::DE441Provider& de441,
                             const time::EpochTDB& t_obs,
                             const Eigen::Vector3d& observatory_gcrf);

/// Heliocentric ecliptic observer position [m].
Eigen::Vector3d observer_helio_ecl_m(const ObserverPlace& place);

/// Observer-to-asteroid vector [m], ecliptic, from heliocentric ecliptic
/// positions.
Eigen::Vector3d topocentric_rho_ecl(const Eigen::Vector3d& asteroid_helio_ecl,
                                    const Eigen::Vector3d& observer_helio_ecl);

/// Ecliptic vector [m] rotated to GCRF.
Eigen::Vector3d equatorial_of(const Eigen::Vector3d& rho_ecl);

/// Writes the ecliptic longitude and the geometric RA of the verbose
/// output.
void print_direction(const Eigen::Vector3d& rho_ecl,
                     const Eigen::Vector3d& rho_eq);

/// Writes the observer position of the verbose output.
void print_observer(const ObserverPlace& place,
                    const Eigen::Vector3d& observer_helio_ecl);

/// Aberration and deflection for a topocentric observer.
Eigen::Vector3d topocentric_corrected(const Eigen::Vector3d& rho_eq,
                                      const ObserverPlace& place,
                                      const Eigen::Vector3d& earth_velocity,
                                      const AstDynConfig& cfg);

/// Aberration and deflection for the geocentre.
Eigen::Vector3d geocentric_corrected(const Eigen::Vector3d& rho_eq,
                                     ephemeris::DE441Provider& de441,
                                     const time::EpochTDB& t_obs,
                                     const AstrometricSettings& settings);

}  // namespace astdyn::astrometry::places

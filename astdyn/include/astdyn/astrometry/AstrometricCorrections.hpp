#ifndef ASTDYN_ASTROMETRY_ASTROMETRIC_CORRECTIONS_HPP
#define ASTDYN_ASTROMETRY_ASTROMETRIC_CORRECTIONS_HPP

#include <Eigen/Dense>

namespace astdyn::astrometry {

/**
 * @brief Applica l'aberrazione differenziale (Stellar/Planetary Aberration).
 *
 * @param rho_eq Vettore posizione geocentrico (Equatoriale J2000).
 * @param earth_velocity_eq Vettore velocità della Terra (Equatoriale J2000,
 * km/s).
 * @return Vettore corretto per l'aberrazione.
 */
Eigen::Vector3d aberrazione_differenziale(
    const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& earth_velocity_eq);

/**
 * @brief Applica la deflessione relativistica (Gravitational Light Deflection).
 *
 * @param rho_eq Vettore posizione geocentrico (Equatoriale J2000).
 * @param observer_to_sun_eq Vettore dall'osservatore al Sole (Equatoriale
 * J2000), in metri.
 * @return Vettore corretto per la deflessione gravitazionale.
 */
Eigen::Vector3d deflessione_relativistica(
    const Eigen::Vector3d& rho_eq, const Eigen::Vector3d& observer_to_sun_eq);

/**
 * @brief Direction of a source at a finite distance bent by the Sun.
 *
 * ERFA eraLd (Klioner 2003, eq. 70) with q the Sun-to-source direction: an
 * asteroid is deflected less than a star in the same direction, and for an
 * occultation only the difference between the two moves the shadow.
 *
 * @param observer_to_source_m Observer-to-source vector [m].
 * @param observer_to_sun_m Observer-to-Sun vector [m].
 * @return Unit vector of the deflected direction.
 */
Eigen::Vector3d deflected_finite_source(
    const Eigen::Vector3d& observer_to_source_m,
    const Eigen::Vector3d& observer_to_sun_m);

}  // namespace astdyn::astrometry

#endif  // ASTDYN_ASTROMETRY_ASTROMETRIC_CORRECTIONS_HPP

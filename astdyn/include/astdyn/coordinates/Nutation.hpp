/**
 * @file Nutation.hpp
 * @brief Nutation IAU 2000A/2006A and CIO locator s (IAU 2006/2000A).
 *
 * Full series: 678 luni-solar and 687 planetary terms (MHB2000), as in
 * ERFA eraNut00a/eraNut06a and eraS06. Tested against pyerfa.
 */
#ifndef ASTDYN_COORDINATES_NUTATION_HPP
#define ASTDYN_COORDINATES_NUTATION_HPP

namespace astdyn::coordinates {

struct NutationAngles {
    double longitude_rad;  ///< nutation in longitude, delta psi
    double obliquity_rad;  ///< nutation in obliquity, delta epsilon
};

/// Nutation IAU 2000A; t_centuries is TT in Julian centuries since J2000.0.
[[nodiscard]] NutationAngles nutation_iau2000a(double t_centuries);

/// IAU 2000A with the IAU 2006 adjustments (J2 rate and obliquity), as
/// required with the IAU 2006 precession.
[[nodiscard]] NutationAngles nutation_iau2006a(double t_centuries);

/// CIO locator s (IAU 2006/2000A) from the CIP coordinates x_rad, y_rad.
[[nodiscard]] double cio_locator_rad(double t_centuries, double x_rad,
                                     double y_rad);

/// TIO locator s' (IAU 2000), from the mean secular rate of -47 microarcsec per
/// century.
[[nodiscard]] double tio_locator_rad(double t_centuries);

}  // namespace astdyn::coordinates

#endif

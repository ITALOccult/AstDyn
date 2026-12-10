/**
 * @file AstDysEquinoctial.cpp
 * @brief Conversion of AstDyS equinoctial elements to Keplerian elements.
 */

#include <astdyn/core/Constants.hpp>
#include <astdyn/io/AstDysOrbitFitter.hpp>
#include <cmath>

namespace astdyn::io {
namespace {

/// Angles of the orbit plane and of the perihelion, in radians.
struct EquinoctialAngles {
    double inclination_rad;
    double node_rad;
    double perihelion_longitude_rad;
};

double positive_angle_rad(double angle_rad) {
    return angle_rad < 0 ? angle_rad + 2.0 * constants::PI : angle_rad;
}

EquinoctialAngles angles_of(const AstDysEquinoctial& elements) {
    const double tan_half_i =
        std::sqrt(elements.p * elements.p + elements.q * elements.q);
    return {2.0 * std::atan(tan_half_i),
            positive_angle_rad(std::atan2(elements.p, elements.q)),
            positive_angle_rad(std::atan2(elements.h, elements.k))};
}

double mean_anomaly_rad(double lambda_deg, double perihelion_longitude_rad) {
    // lambda is in DEGREES (OEF2.0), the perihelion longitude in radians.
    double mean_rad =
        lambda_deg * constants::DEG_TO_RAD - perihelion_longitude_rad;
    while (mean_rad < 0) mean_rad += 2.0 * constants::PI;
    while (mean_rad >= 2.0 * constants::PI) mean_rad -= 2.0 * constants::PI;
    return mean_rad;
}

}  // namespace

physics::KeplerianStateTyped<core::ECLIPJ2000>
AstDysOrbitFitter::equinoctial_to_keplerian(const AstDysEquinoctial& elements,
                                            time::EpochTDB epoch) {
    const double e =
        std::sqrt(elements.h * elements.h + elements.k * elements.k);
    const auto angles = angles_of(elements);
    const double omega_rad =
        positive_angle_rad(angles.perihelion_longitude_rad - angles.node_rad);
    const double mean_rad =
        mean_anomaly_rad(elements.lambda_deg, angles.perihelion_longitude_rad);
    // from_traditional takes a in AU, as AstDyS writes it.
    return physics::KeplerianStateTyped<core::ECLIPJ2000>::from_traditional(
        epoch,
        {elements.a_au, e, angles.inclination_rad * constants::RAD_TO_DEG,
         angles.node_rad * constants::RAD_TO_DEG,
         omega_rad * constants::RAD_TO_DEG, mean_rad * constants::RAD_TO_DEG},
        physics::GravitationalParameter::sun());
}

}  // namespace astdyn::io

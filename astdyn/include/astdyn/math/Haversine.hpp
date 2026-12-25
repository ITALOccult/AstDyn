/**
 * @file Haversine.hpp
 * @brief Angle between two directions, accurate for small separations too.
 */
#ifndef ASTDYN_MATH_HAVERSINE_HPP
#define ASTDYN_MATH_HAVERSINE_HPP

#include <cmath>

namespace astdyn::math {

/// Differences of longitude and latitude of two directions [rad].
struct AngleSteps {
    double longitude_rad = 0.0;
    double latitude_rad = 0.0;
};

/// Angle [rad] between two directions at latitudes @p latitude1_rad and
/// @p latitude2_rad, @p step apart.
[[nodiscard]] inline double haversine_rad(const AngleSteps& step,
                                          double latitude1_rad,
                                          double latitude2_rad) {
    const double half_longitude = std::sin(step.longitude_rad / 2.0);
    const double half_latitude = std::sin(step.latitude_rad / 2.0);
    const double a = half_latitude * half_latitude +
                     std::cos(latitude1_rad) * std::cos(latitude2_rad) *
                         half_longitude * half_longitude;
    return 2.0 * std::atan2(std::sqrt(a), std::sqrt(1.0 - a));
}

}  // namespace astdyn::math

#endif  // ASTDYN_MATH_HAVERSINE_HPP

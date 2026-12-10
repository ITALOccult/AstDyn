/**
 * @file GRKNCoefficients.hpp
 * @brief Butcher-Nystrom tableau RKN6(4)6FM (Dormand, El-Mikkawy, Prince 1987,
 * Table 5) (constants only).
 */
#ifndef ASTDYN_PROPAGATION_GRKN_COEFFICIENTS_HPP
#define ASTDYN_PROPAGATION_GRKN_COEFFICIENTS_HPP

#include <array>

namespace astdyn::propagation::grkn {

/// Stages of RKN6(4)6FM.
inline constexpr int STAGES = 6;

inline constexpr std::array<double, STAGES> C = {
    {0.0, 1.0 / 10.0, 3.0 / 10.0, 7.0 / 10.0, 17.0 / 25.0, 1.0}};

inline constexpr std::array<double, STAGES> BHAT = {
    {151.0 / 2142.0, 5.0 / 116.0, 385.0 / 1368.0, 55.0 / 168.0,
     -6250.0 / 28101.0, 0.0}};

inline constexpr std::array<double, STAGES> BHATD = {
    {151.0 / 2142.0, 25.0 / 522.0, 275.0 / 684.0, 275.0 / 252.0,
     -78125.0 / 112404.0, 1.0 / 12.0}};

inline constexpr std::array<double, STAGES> B = {
    {1349.0 / 157500.0, 7873.0 / 50000.0, 192199.0 / 900000.0,
     521683.0 / 2100000.0, -16.0 / 125.0, 0.0}};

inline constexpr std::array<double, STAGES> BD = {
    {1349.0 / 157500.0, 7873.0 / 45000.0, 27457.0 / 90000.0,
     521683.0 / 630000.0, -2.0 / 5.0, 1.0 / 12.0}};

}  // namespace astdyn::propagation::grkn

#endif  // ASTDYN_PROPAGATION_GRKN_COEFFICIENTS_HPP

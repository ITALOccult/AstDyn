#ifndef ASTDYN_CORE_PHYSICS_TYPES_HPP
#define ASTDYN_CORE_PHYSICS_TYPES_HPP

#include "astdyn/core/Constants.hpp"
#include <cmath>
#include <compare>

namespace astdyn::physics {

/**
 * @brief Sum, difference, scaling and ordering of a quantity stored as one
 * double in a fixed unit (the unit is the one of the derived class).
 */
template <typename Derived>
class ScalarQuantity {
public:
    [[nodiscard]] constexpr Derived operator+(
        const Derived& other) const noexcept {
        return made(value_ + other.value());
    }
    [[nodiscard]] constexpr Derived operator-(
        const Derived& other) const noexcept {
        return made(value_ - other.value());
    }
    [[nodiscard]] constexpr Derived operator*(double scalar) const noexcept {
        return made(value_ * scalar);
    }
    [[nodiscard]] constexpr Derived operator/(double scalar) const noexcept {
        return made(value_ / scalar);
    }
    constexpr Derived& operator+=(const Derived& other) noexcept {
        value_ += other.value();
        return static_cast<Derived&>(*this);
    }
    constexpr Derived& operator-=(const Derived& other) noexcept {
        value_ -= other.value();
        return static_cast<Derived&>(*this);
    }
    [[nodiscard]] constexpr bool operator==(
        const ScalarQuantity&) const noexcept = default;
    [[nodiscard]] constexpr auto operator<=>(
        const ScalarQuantity&) const noexcept = default;

protected:
    constexpr ScalarQuantity() noexcept = default;
    explicit constexpr ScalarQuantity(double value) noexcept : value_(value) {}
    /// The stored number, in the unit of the derived class.
    [[nodiscard]] constexpr double value() const noexcept { return value_; }

private:
    static constexpr Derived made(double value) noexcept {
        Derived quantity;
        static_cast<ScalarQuantity&>(quantity).value_ = value;
        return quantity;
    }
    double value_ = 0.0;
};

// ============================================================================
// Distance
// ============================================================================
/// Distance, stored in meters (SI).
class Distance : public ScalarQuantity<Distance> {
public:
    constexpr Distance() noexcept = default;

    [[nodiscard]] static constexpr Distance from_si(double m) noexcept {
        return Distance(m);
    }
    [[nodiscard]] static constexpr Distance from_m(double m) noexcept {
        return Distance(m);
    }
    [[nodiscard]] static constexpr Distance from_km(double km) noexcept {
        return Distance(km * constants::METERS_PER_KM);
    }
    [[nodiscard]] static constexpr Distance from_au(double au) noexcept {
        return Distance(au * constants::AU * constants::METERS_PER_KM);
    }
    [[nodiscard]] static constexpr Distance zero() noexcept {
        return Distance(0.0);
    }

    [[nodiscard]] constexpr double to_m() const noexcept { return value(); }
    [[nodiscard]] constexpr double to_km() const noexcept {
        return value() / constants::METERS_PER_KM;
    }
    [[nodiscard]] constexpr double to_au() const noexcept {
        return value() / (constants::AU * constants::METERS_PER_KM);
    }

private:
    explicit constexpr Distance(double m) noexcept : ScalarQuantity(m) {}
};

/**
 * @brief Distance in Astronomical Units (AU)
 * Specialized for numerically stable orbital integration.
 */
class DistanceAU : public ScalarQuantity<DistanceAU> {
public:
    constexpr DistanceAU() noexcept = default;
    [[nodiscard]] static constexpr DistanceAU from_au(double au) noexcept {
        return DistanceAU(au);
    }
    [[nodiscard]] static constexpr DistanceAU from_si(Distance dist) noexcept {
        return DistanceAU(dist.to_au());
    }

    [[nodiscard]] constexpr double to_au() const noexcept { return value(); }
    [[nodiscard]] constexpr Distance to_si() const noexcept {
        return Distance::from_au(value());
    }

private:
    explicit constexpr DistanceAU(double au) noexcept : ScalarQuantity(au) {}
};

// ============================================================================
// Velocity
// ============================================================================
/// Velocity, stored in m/s (SI).
class Velocity : public ScalarQuantity<Velocity> {
public:
    constexpr Velocity() noexcept = default;

    [[nodiscard]] static constexpr Velocity from_si(double ms) noexcept {
        return Velocity(ms);
    }
    [[nodiscard]] static constexpr Velocity from_ms(double ms) noexcept {
        return Velocity(ms);
    }
    [[nodiscard]] static constexpr Velocity from_km_s(double kms) noexcept {
        return Velocity(kms * constants::METERS_PER_KM);
    }
    [[nodiscard]] static constexpr Velocity from_au_d(double aud) noexcept {
        return Velocity(aud * (constants::AU * constants::METERS_PER_KM) /
                        constants::SECONDS_PER_DAY);
    }
    [[nodiscard]] static constexpr Velocity zero() noexcept {
        return Velocity(0.0);
    }

    [[nodiscard]] constexpr double to_ms() const noexcept { return value(); }
    [[nodiscard]] constexpr double to_km_s() const noexcept {
        return value() / constants::METERS_PER_KM;
    }
    [[nodiscard]] constexpr double to_au_d() const noexcept {
        return value() * constants::SECONDS_PER_DAY /
               (constants::AU * constants::METERS_PER_KM);
    }

private:
    explicit constexpr Velocity(double ms) noexcept : ScalarQuantity(ms) {}
};

/**
 * @brief Velocity in AU per day (AUD)
 */
class VelocityAUD : public ScalarQuantity<VelocityAUD> {
public:
    constexpr VelocityAUD() noexcept = default;
    [[nodiscard]] static constexpr VelocityAUD from_au_d(double aud) noexcept {
        return VelocityAUD(aud);
    }
    [[nodiscard]] static constexpr VelocityAUD from_si(Velocity v) noexcept {
        return VelocityAUD(v.to_au_d());
    }

    [[nodiscard]] constexpr double to_au_d() const noexcept { return value(); }
    [[nodiscard]] constexpr Velocity to_si() const noexcept {
        return Velocity::from_au_d(value());
    }

private:
    explicit constexpr VelocityAUD(double aud) noexcept : ScalarQuantity(aud) {}
};

// ============================================================================
// Acceleration
// ============================================================================
/// Acceleration, stored in m/s^2 (SI).
class Acceleration : public ScalarQuantity<Acceleration> {
public:
    constexpr Acceleration() noexcept = default;

    [[nodiscard]] static constexpr Acceleration from_si(double ms2) noexcept {
        return Acceleration(ms2);
    }
    [[nodiscard]] static constexpr Acceleration from_ms2(double ms2) noexcept {
        return Acceleration(ms2);
    }
    [[nodiscard]] static constexpr Acceleration from_au_d2(
        double aud2) noexcept {
        return Acceleration(aud2 * (constants::AU * constants::METERS_PER_KM) /
                            (constants::SECONDS_PER_DAY *
                             constants::SECONDS_PER_DAY));
    }
    [[nodiscard]] static constexpr Acceleration zero() noexcept {
        return Acceleration(0.0);
    }

    [[nodiscard]] constexpr double to_ms2() const noexcept { return value(); }
    [[nodiscard]] constexpr double to_au_d2() const noexcept {
        return value() /
               ((constants::AU * constants::METERS_PER_KM) /
                (constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY));
    }

private:
    explicit constexpr Acceleration(double ms2) noexcept
        : ScalarQuantity(ms2) {}
};

/**
 * @brief Acceleration in AU per day^2
 */
class AccelerationAUD2 : public ScalarQuantity<AccelerationAUD2> {
public:
    constexpr AccelerationAUD2() noexcept = default;
    [[nodiscard]] static constexpr AccelerationAUD2 from_au_d2(
        double aud2) noexcept {
        return AccelerationAUD2(aud2);
    }

    [[nodiscard]] constexpr double to_au_d2() const noexcept {
        return value();
    }
    [[nodiscard]] constexpr Acceleration to_si() const noexcept {
        return Acceleration::from_au_d2(value());
    }

private:
    explicit constexpr AccelerationAUD2(double aud2) noexcept
        : ScalarQuantity(aud2) {}
};

// ============================================================================
// Gravitational Parameter (GM)
// ============================================================================
/// Gravitational parameter, stored in m^3/s^2 (SI).
class GravitationalParameter {
public:
    constexpr GravitationalParameter() noexcept : value_m3s2_(0.0) {}

    [[nodiscard]] static constexpr GravitationalParameter from_si(
        double m3s2) noexcept {
        return GravitationalParameter(m3s2);
    }
    [[nodiscard]] static constexpr GravitationalParameter from_m3_s2(
        double m3s2) noexcept {
        return GravitationalParameter(m3s2);
    }
    [[nodiscard]] static constexpr GravitationalParameter from_km3_s2(
        double km3s2) noexcept {
        return GravitationalParameter(km3s2 * constants::M3_PER_KM3);
    }
    [[nodiscard]] static constexpr GravitationalParameter from_au3_d2(
        double au3d2) noexcept {
        return GravitationalParameter(au3d2 * m3_s2_per_au3_d2());
    }

    [[nodiscard]] constexpr double to_m3_s2() const noexcept {
        return value_m3s2_;
    }
    [[nodiscard]] constexpr double to_km3_s2() const noexcept {
        return value_m3s2_ / constants::M3_PER_KM3;
    }
    [[nodiscard]] constexpr double to_au3_d2() const noexcept {
        return value_m3s2_ / m3_s2_per_au3_d2();
    }

    // Built-in standard GMs
    [[nodiscard]] static constexpr GravitationalParameter sun() noexcept {
        return from_km3_s2(constants::GM_SUN);  // DE440, see Constants.hpp
    }

private:
    explicit constexpr GravitationalParameter(double m3s2) noexcept
        : value_m3s2_(m3s2) {}
    /// 1 AU^3/day^2 in m^3/s^2.
    static constexpr double m3_s2_per_au3_d2() noexcept {
        constexpr double au_m = constants::AU * constants::METERS_PER_KM;
        return (au_m * au_m * au_m) /
               (constants::SECONDS_PER_DAY * constants::SECONDS_PER_DAY);
    }
    double value_m3s2_;  // Internal representation is always m³/s² (SI)
};

// ============================================================================
// Constants
// ============================================================================

struct SpeedOfLight {
    // Non-instantiable static class
    SpeedOfLight() = delete;

    [[nodiscard]] static constexpr Velocity as_velocity() noexcept {
        return Velocity::from_km_s(constants::C_LIGHT);
    }
    [[nodiscard]] static constexpr double to_ms() noexcept {
        return constants::C_LIGHT * constants::METERS_PER_KM;
    }
    [[nodiscard]] static constexpr double to_au_d() noexcept {
        return (constants::C_LIGHT * constants::METERS_PER_KM) *
               constants::SECONDS_PER_DAY /
               (constants::AU * constants::METERS_PER_KM);
    }
};

}  // namespace astdyn::physics

#endif  // ASTDYN_CORE_PHYSICS_TYPES_HPP

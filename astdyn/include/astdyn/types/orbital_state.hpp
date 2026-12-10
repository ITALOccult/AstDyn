#ifndef ASTDYN_TYPES_ORBAL_STATE_HPP
#define ASTDYN_TYPES_ORBAL_STATE_HPP

#include <array>
#include <type_traits>
#include <optional>
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"

namespace astdyn::types {

// --- Representation Tags ---
struct CartesianTag {};
struct KeplerianTag {};
struct EquinoctialTag {};

// --- Unit Tags (for Cartesian states) ---
// Position in meters, velocity in m/s
struct MeterTag {};
// Position in km, velocity in km/s
struct KilometerTag {};
// Position in AU, velocity in AU/day
struct AuDayTag {};

/// A representation without named accessors (equinoctial).
class NoAccessors {};

/// Position (x, y, z) and velocity (vx, vy, vz) of a Cartesian state.
template <typename Derived>
class CartesianAccessors {
public:
    [[nodiscard]] constexpr double x() const noexcept { return at(0); }
    [[nodiscard]] constexpr double y() const noexcept { return at(1); }
    [[nodiscard]] constexpr double z() const noexcept { return at(2); }
    [[nodiscard]] constexpr double vx() const noexcept {
        return at(SPACE_DIMENSIONS);
    }
    [[nodiscard]] constexpr double vy() const noexcept {
        return at(SPACE_DIMENSIONS + 1);
    }
    [[nodiscard]] constexpr double vz() const noexcept {
        return at(SPACE_DIMENSIONS + 2);
    }

private:
    constexpr double at(int index) const noexcept {
        return static_cast<const Derived&>(*this).raw_values()[index];
    }
};

/// Elements (a, e, i, Omega, omega, M) of a Keplerian state.
template <typename Derived>
class KeplerianAccessors {
public:
    [[nodiscard]] constexpr double a() const noexcept { return at(0); }
    [[nodiscard]] constexpr double e() const noexcept { return at(1); }
    [[nodiscard]] constexpr double i() const noexcept { return at(2); }
    [[nodiscard]] constexpr double raan() const noexcept {
        return at(ASCENDING_NODE_INDEX);
    }
    [[nodiscard]] constexpr double arg_peri() const noexcept {
        return at(PERIAPSIS_ARGUMENT_INDEX);
    }
    [[nodiscard]] constexpr double m_anomaly() const noexcept {
        return at(MEAN_ANOMALY_INDEX);
    }

private:
    constexpr double at(int index) const noexcept {
        return static_cast<const Derived&>(*this).raw_values()[index];
    }
};

/// Accessors of a state, chosen by its representation.
template <typename RepTag, typename Derived>
using StateAccessors = std::conditional_t<
    std::is_same_v<RepTag, CartesianTag>, CartesianAccessors<Derived>,
    std::conditional_t<std::is_same_v<RepTag, KeplerianTag>,
                       KeplerianAccessors<Derived>, NoAccessors>>;

/**
 * @brief Immutable strongly-typed orbital state.
 *
 * @tparam FrameTag       Reference frame tag (e.g. core::GCRF,
 * core::ECLIPJ2000).
 * @tparam RepTag         Representation tag: CartesianTag, KeplerianTag,
 * EquinoctialTag. It selects the accessors (x()... or a()...).
 * @tparam UnitTag        Unit tag for Cartesian states: MeterTag (default),
 * KilometerTag, AuDayTag. Ignored for Keplerian (elements always in AU/rad).
 *
 * The UnitTag parameter makes the physical units part of the type, so that
 * passing km-valued vectors to a function expecting meters is a compile-time
 * error.
 */
template <typename FrameTag, typename RepTag, typename UnitTag = MeterTag>
class OrbitalState
    : public StateAccessors<RepTag, OrbitalState<FrameTag, RepTag, UnitTag>> {
public:
    using StateData = std::array<double, STATE_SIZE>;

    explicit constexpr OrbitalState(const StateData& data) noexcept
        : values_(data) {}

    [[nodiscard]] static constexpr std::optional<OrbitalState> create(
        const StateData& data) noexcept {
        return OrbitalState(data);
    }

    [[nodiscard]] constexpr const StateData& raw_values() const noexcept {
        return values_;
    }

    /**
     * @brief Converts this Cartesian state to meters/m·s.
     * Returns a new OrbitalState<FrameTag, CartesianTag, MeterTag>.
     * Only meaningful for CartesianTag states.
     */
    template <typename T = RepTag, typename U = UnitTag,
              typename = std::enable_if_t<std::is_same_v<T, CartesianTag>>>
    [[nodiscard]] OrbitalState<FrameTag, CartesianTag, MeterTag> to_meters()
        const noexcept {
        using MeterState = OrbitalState<FrameTag, CartesianTag, MeterTag>;
        if constexpr (std::is_same_v<U, MeterTag>) {
            return MeterState(values_);
        } else if constexpr (std::is_same_v<U, KilometerTag>) {
            return MeterState(
                scaled(constants::METERS_PER_KM, constants::METERS_PER_KM));
        } else {  // AuDayTag
            constexpr double AU_M = constants::AU * constants::METERS_PER_KM;
            constexpr double AU_M_S = AU_M / constants::SECONDS_PER_DAY;
            return MeterState(scaled(AU_M, AU_M_S));
        }
    }

private:
    StateData values_;

    /// Position scaled by @p position_factor, velocity by @p velocity_factor.
    StateData scaled(double position_factor,
                     double velocity_factor) const noexcept {
        StateData result{};
        for (int k = 0; k < SPACE_DIMENSIONS; ++k) {
            result[k] = values_[k] * position_factor;
            result[k + SPACE_DIMENSIONS] =
                values_[k + SPACE_DIMENSIONS] * velocity_factor;
        }
        return result;
    }
};

}  // namespace astdyn::types

#endif  // ASTDYN_TYPES_ORBAL_STATE_HPP

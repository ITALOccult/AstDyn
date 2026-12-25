#ifndef ASTDYN_TIME_EPOCH_HPP
#define ASTDYN_TIME_EPOCH_HPP

#include "astdyn/core/Constants.hpp"
#include "astdyn/time/TimeConstants.hpp"

#include <compare>

namespace astdyn::time {

// ============================================================================
// Time Scales Tags
// ============================================================================
struct UTC_tag {};
struct TDB_tag {};
struct TT_tag {};
struct TAI_tag {};
/// Universal Time 1: UTC + DUT1. The scale the Earth Rotation Angle needs.
struct UT1_tag {};

// ============================================================================
// Time Duration
// ============================================================================
/// A number of SI seconds, read in the units in use.
class TimeSpanReadings {
public:
    [[nodiscard]] constexpr double to_seconds() const noexcept {
        return seconds_;
    }
    [[nodiscard]] constexpr double to_minutes() const noexcept {
        return seconds_ / constants::SECONDS_PER_MINUTE;
    }
    [[nodiscard]] constexpr double to_hours() const noexcept {
        return seconds_ / constants::SECONDS_PER_HOUR;
    }
    [[nodiscard]] constexpr double to_days() const noexcept {
        return seconds_ / constants::SECONDS_PER_DAY;
    }

    /// Comparisons, as those of the seconds (NaN compares unordered).
    [[nodiscard]] constexpr auto operator<=>(
        const TimeSpanReadings&) const noexcept = default;

protected:
    constexpr TimeSpanReadings() noexcept = default;
    explicit constexpr TimeSpanReadings(double s) noexcept : seconds_(s) {}
    double seconds_ = 0.0;  // Internal representation: seconds (SI)
};

/// A span of time, held in SI seconds. Arithmetic is below the class.
class TimeDuration : public TimeSpanReadings {
public:
    constexpr TimeDuration() noexcept = default;

    [[nodiscard]] static constexpr TimeDuration from_seconds(
        double s) noexcept {
        return TimeDuration(s);
    }
    [[nodiscard]] static constexpr TimeDuration from_minutes(
        double m) noexcept {
        return TimeDuration(m * constants::SECONDS_PER_MINUTE);
    }
    [[nodiscard]] static constexpr TimeDuration from_hours(double h) noexcept {
        return TimeDuration(h * constants::SECONDS_PER_HOUR);
    }
    [[nodiscard]] static constexpr TimeDuration from_days(double d) noexcept {
        return TimeDuration(d * constants::SECONDS_PER_DAY);
    }
    [[nodiscard]] static constexpr TimeDuration zero() noexcept {
        return TimeDuration(0.0);
    }

private:
    explicit constexpr TimeDuration(double s) noexcept : TimeSpanReadings(s) {}
};

// ============================================================================
// Strongly-Typed Epoch (Time Coordinate)
// ============================================================================
/// An instant on the time scale ScaleTag, held as an MJD. Epochs of different
/// scales can be neither compared nor subtracted: the operators below and
/// the defaulted comparisons take one ScaleTag only.
template <typename ScaleTag>
class Epoch {
public:
    constexpr Epoch() noexcept : mjd_(0.0) {}

    [[nodiscard]] static constexpr Epoch from_mjd(double mjd_val) noexcept {
        return Epoch(mjd_val);
    }
    [[nodiscard]] static constexpr Epoch from_jd(double jd_val) noexcept {
        return Epoch(jd_val - MJD_ZERO_JD);
    }

    [[nodiscard]] constexpr double mjd() const noexcept { return mjd_; }
    [[nodiscard]] constexpr double jd() const noexcept {
        return mjd_ + MJD_ZERO_JD;
    }

    /// Equality and ordering are those of the MJD.
    [[nodiscard]] constexpr auto operator<=>(const Epoch&) const noexcept =
        default;

private:
    explicit constexpr Epoch(double mjd_val) noexcept : mjd_(mjd_val) {}
    double mjd_;  // Internal representation is always Modified Julian Date
};

// ============================================================================
// Arithmetic
// ============================================================================
[[nodiscard]] constexpr TimeDuration operator+(const TimeDuration& a,
                                               const TimeDuration& b) noexcept {
    return TimeDuration::from_seconds(a.to_seconds() + b.to_seconds());
}
[[nodiscard]] constexpr TimeDuration operator-(const TimeDuration& a,
                                               const TimeDuration& b) noexcept {
    return TimeDuration::from_seconds(a.to_seconds() - b.to_seconds());
}
constexpr TimeDuration& operator+=(TimeDuration& a,
                                   const TimeDuration& b) noexcept {
    return a = a + b;
}
constexpr TimeDuration& operator-=(TimeDuration& a,
                                   const TimeDuration& b) noexcept {
    return a = a - b;
}
[[nodiscard]] constexpr TimeDuration operator*(const TimeDuration& a,
                                               double scalar) noexcept {
    return TimeDuration::from_seconds(a.to_seconds() * scalar);
}
[[nodiscard]] constexpr TimeDuration operator/(const TimeDuration& a,
                                               double scalar) noexcept {
    return TimeDuration::from_seconds(a.to_seconds() / scalar);
}

/// The span between two epochs of the SAME scale.
template <typename ScaleTag>
[[nodiscard]] constexpr TimeDuration operator-(
    const Epoch<ScaleTag>& a, const Epoch<ScaleTag>& b) noexcept {
    return TimeDuration::from_days(a.mjd() - b.mjd());
}
/// Advancing an epoch by a TimeDuration yields the same scale.
template <typename ScaleTag>
[[nodiscard]] constexpr Epoch<ScaleTag> operator+(
    const Epoch<ScaleTag>& epoch, const TimeDuration& dt) noexcept {
    return Epoch<ScaleTag>::from_mjd(epoch.mjd() + dt.to_days());
}
template <typename ScaleTag>
[[nodiscard]] constexpr Epoch<ScaleTag> operator-(
    const Epoch<ScaleTag>& epoch, const TimeDuration& dt) noexcept {
    return Epoch<ScaleTag>::from_mjd(epoch.mjd() - dt.to_days());
}
template <typename ScaleTag>
constexpr Epoch<ScaleTag>& operator+=(Epoch<ScaleTag>& epoch,
                                      const TimeDuration& dt) noexcept {
    return epoch = epoch + dt;
}
template <typename ScaleTag>
constexpr Epoch<ScaleTag>& operator-=(Epoch<ScaleTag>& epoch,
                                      const TimeDuration& dt) noexcept {
    return epoch = epoch - dt;
}

// ============================================================================
// Type Aliases
// ============================================================================
using EpochUTC = Epoch<UTC_tag>;
using EpochTDB = Epoch<TDB_tag>;
using EpochTT = Epoch<TT_tag>;
using EpochTAI = Epoch<TAI_tag>;
using EpochUT1 = Epoch<UT1_tag>;

}  // namespace astdyn::time

#endif  // ASTDYN_TIME_EPOCH_HPP

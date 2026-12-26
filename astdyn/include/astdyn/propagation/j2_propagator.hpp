#ifndef ASTDYN_PROPAGATION_J2_PROPAGATOR_HPP
#define ASTDYN_PROPAGATION_J2_PROPAGATOR_HPP

#include "propagator_base.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/core/Dimensions.hpp"
#include "astdyn/propagation/OrbitalElementsDefaults.hpp"
#include <cmath>

namespace astdyn::propagation {

using types::KeplerianTag;
namespace constants = ::astdyn::constants;

/** @brief Common factor of the secular rates, from the mean motion @p n. */
[[nodiscard]] constexpr double j2_rate_factor(const double a, const double e,
                                              const double n) noexcept {
    const double p = a * (1.0 - e * e);
    return J2_RATE_FACTOR * constants::EARTH_J2 *
           std::pow(constants::R_EARTH_EQUATORIAL / p, 2.0) * n;
}

/**
 * @brief Secular drift rates for J2 perturbation.
 * CTFYH: Extracted logic for readability and complexity reduction.
 */
struct J2Rates {
    const double raan_dot;
    const double omega_dot;
    const double m_dot;

    /** @brief Computes secular rates based on Earth J2 model. */
    static constexpr J2Rates compute(const double a, const double e,
                                     const double i, const double mu) noexcept {
        const double n = std::sqrt(mu / (a * a * a));
        const double factor = j2_rate_factor(a, e, n);
        const double cos_i = std::cos(i);
        return J2Rates{
            -2.0 * factor * cos_i,
            factor * (J2_PERIAPSIS_COEFFICIENT * cos_i * cos_i - 1.0),
            n + factor * std::sqrt(1.0 - e * e) *
                    (J2_MEAN_ANOMALY_COEFFICIENT * cos_i * cos_i - 1.0)};
    }
};

/**
 * @brief Secular J2 Propagator for Keplerian elements.
 * CTFYH adherence: Max 3 constructor parameters, const methods, explicit.
 */
template <typename Frame>
class J2Propagator final : public AnalyticalPropagator<Frame, KeplerianTag> {
public:
    explicit constexpr J2Propagator(const double gm) noexcept : mu_(gm) {}

    [[nodiscard]] std::optional<TimedState<Frame, KeplerianTag>> propagate(
        const TimedState<Frame, KeplerianTag>& initial,
        const time::EpochTDB& target_time) const override {
        const double dt_days = target_time.mjd() - initial.instant.mjd();
        if (dt_days < 0.0) return std::nullopt;

        const double dt_sec = dt_days * constants::SECONDS_PER_DAY;
        const auto rates = J2Rates::compute(
            initial.state.a(), initial.state.e(), initial.state.i(), mu_);

        auto data = initial.state.raw_values();
        data[ASCENDING_NODE_INDEX] += rates.raan_dot * dt_sec;
        data[PERIAPSIS_ARGUMENT_INDEX] += rates.omega_dot * dt_sec;
        data[MEAN_ANOMALY_INDEX] += rates.m_dot * dt_sec;

        return TimedState<Frame, KeplerianTag>(
            types::OrbitalState<Frame, KeplerianTag>(data), target_time);
    }

private:
    const double mu_;
};

}  // namespace astdyn::propagation

#endif  // ASTDYN_PROPAGATION_J2_PROPAGATOR_HPP

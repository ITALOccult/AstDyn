/**
 * @file SearchUncertainty.cpp
 * @brief Phase 7: the orbit covariance propagated to each event.
 */
#include "astdyn/pipeline/Export.hpp"
#include "astdyn/pipeline/Search.hpp"

#include <optional>

namespace astdyn::pipeline {

namespace {

/// The covariance and the state it belongs to, as used for one body.
struct OrbitUncertainty {
    const astdyn::Matrix6d& covariance_au_day;
    const CartesianState& state;
};

/// The body's own covariance at its initial state, when it has both.
std::optional<OrbitUncertainty> own_uncertainty(const PreparedBody* body) {
    if (body == nullptr || !body->initial_state || !body->covariance_au_day)
        return std::nullopt;
    return OrbitUncertainty{*body->covariance_au_day, *body->initial_state};
}

/// The body's own covariance; else the fallback, with its own state or the
/// body's; nothing when neither is there.
std::optional<OrbitUncertainty> uncertainty_for(
    const PreparedBody* body,
    const std::optional<FallbackCovariance>& fallback) {
    if (auto own = own_uncertainty(body)) return own;
    if (!fallback) return std::nullopt;
    if (fallback->state)
        return OrbitUncertainty{fallback->covariance_au_day, *fallback->state};
    if (body != nullptr && body->initial_state)
        return OrbitUncertainty{fallback->covariance_au_day,
                                *body->initial_state};
    return std::nullopt;
}

/// The archive answers about ten queries per minute: one for all the stars.
void prefetch_needed_errors(const std::vector<Candidate>& candidates,
                            const BodySet& bodies,
                            const std::optional<FallbackCovariance>& fallback) {
    std::vector<Candidate> needed;
    for (const auto& candidate : candidates) {
        if (uncertainty_for(bodies.find(candidate.asteroid_id), fallback))
            needed.push_back(candidate);
    }
    prefetch_star_errors(needed);
}

}  // namespace

void apply_uncertainty(std::vector<Candidate>& candidates,
                       const BodySet& bodies,
                       const std::optional<FallbackCovariance>& fallback,
                       AstDynEngine& engine) {
    prefetch_needed_errors(candidates, bodies, fallback);
    for (auto& candidate : candidates) {
        const auto uncertainty =
            uncertainty_for(bodies.find(candidate.asteroid_id), fallback);
        if (!uncertainty) continue;
        astrometry::OccultationLogic::apply_uncertainty(
            candidate.params,
            {candidate.star, uncertainty->covariance_au_day,
             uncertainty->state},
            engine);
    }
}

}  // namespace astdyn::pipeline

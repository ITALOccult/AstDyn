#include "astdyn/pipeline/BodySet.hpp"

#include "astdyn/pipeline/OrbitNongrav.hpp"
#include "astdyn/propagation/OrbitalElements.hpp"

#include <stdexcept>

namespace astdyn::pipeline {

BodyRegistry::BodyRegistry(const AstDynConfig& engine_config,
                           const TimeWindow& window)
    : window_(window), ephemerides_(engine_config) {}

void BodySet::add_asteroid(const std::string& id, const LoadedOrbit& orbit,
                           const AsteroidPhysics& physics) {
    const auto own_config = with_nongrav(ephemerides_.config(), orbit.nongrav);
    ephemerides_.add_asteroid(id, orbit.elements,
                              {window_.start, window_.end}, &own_config);
    PreparedBody body{id, physics, orbit.elements, std::nullopt,
                      orbit.covariance_au_day, orbit.source,
                      orbit.is_gaia_fpr_missing, orbit.fit};
    body.initial_state = propagation::keplerian_to_cartesian(orbit.elements);
    remember(std::move(body));
}

void BodySet::add_spk_body(const std::string& id, int naif_id,
                           std::shared_ptr<io::SPKReader> kernel,
                           const AsteroidPhysics& physics) {
    ephemerides_.add_system_body(id, naif_id, *kernel,
                                 {window_.start, window_.end});
    kernels_.push_back(std::move(kernel));
    remember(
        PreparedBody{id, physics, std::nullopt, std::nullopt, std::nullopt});
}

void BodySet::add_satellite(const std::string& id,
                            const std::string& primary_id,
                            const MutualOrbit& orbit,
                            const AsteroidPhysics& physics) {
    const PreparedBody* primary = find(primary_id);
    if (primary == nullptr || !primary->elements)
        throw std::runtime_error("il primario '" + primary_id +
                                 "' non e' fra i corpi caricati");
    if (orbit.period_days <= 0.0)
        throw std::runtime_error(
            "manca 'orbit.period_days', necessario per il parametro "
            "gravitazionale");
    ephemerides_.add_orbiting_body(id, *primary->elements, orbit,
                                   {window_.start, window_.end});
    remember(
        PreparedBody{id, physics, std::nullopt, std::nullopt, std::nullopt});
}

const PreparedBody* BodyRegistry::find(const std::string& id) const {
    const auto found = bodies_.find(id);
    return (found == bodies_.end()) ? nullptr : &found->second;
}

bool BodyRegistry::has_any_covariance() const {
    for (const auto& [id, body] : bodies_) {
        if (body.covariance_au_day) return true;
    }
    return false;
}

void BodyRegistry::remember(PreparedBody body) {
    ephemerides_.set_diameter(body.id, body.physics.diameter_km);
    if (!bodies_.contains(body.id)) ids_.push_back(body.id);
    const std::string id = body.id;
    bodies_.insert_or_assign(id, std::move(body));
}

}  // namespace astdyn::pipeline

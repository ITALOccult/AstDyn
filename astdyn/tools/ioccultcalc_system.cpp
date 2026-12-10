#include <iostream>

#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// Physical data from system_bodies.<id>; placeholders (10 km, H=15) with a
/// warning.
AsteroidPhysics configured_body_physics(const core::IOCConfig& config,
                                        const std::string& id) {
    const std::string key = "system_bodies." + id;
    AsteroidPhysics physics{config.get<std::string>(key + ".name", ""),
                            config.get<double>(key + ".diameter_km", 0.0), 0.0,
                            config.get<double>(key + ".H", UNSET_H_MAG),
                            DEFAULT_G_SLOPE};
    if (physics.diameter_km <= 0.0) {
        physics.diameter_km = PLACEHOLDER_SATELLITE_DIAMETER_KM;
        std::cout << "[sistema] " << id << ": diametro non specificato, uso "
                  << PLACEHOLDER_SATELLITE_DIAMETER_KM
                  << " km (SEGNAPOSTO). La larghezza dell'ombra e la durata "
                     "dell'evento saranno inattendibili: "
                  << "indicare il valore reale in " << key << ".diameter_km\n";
    }
    if (physics.h_mag > UNSET_H_MAG - 1.0) {
        physics.h_mag = PLACEHOLDER_SATELLITE_H_MAG;
        std::cout << "[sistema] " << id
                  << ": magnitudine assoluta non specificata, uso H="
                  << PLACEHOLDER_SATELLITE_H_MAG
                  << " (segnaposto): il calo di luce sara' indicativo\n";
    }
    return physics;
}

/// Bodies of --bsp / bsp listed by NAIF code in --system-ids / system-ids.
void add_spk_bodies(const std::string& kernel_file,
                    const std::vector<std::string>& naif_ids,
                    const core::IOCConfig& config, BodySet& bodies) {
    if (kernel_file.empty() || naif_ids.empty()) return;
    std::cout << "[ioccultcalc] Aggiunta di " << naif_ids.size()
              << " corpi da BSP: " << kernel_file << "\n";
    auto kernel = std::make_shared<io::SPKReader>(kernel_file);
    for (const auto& id : naif_ids) {
        int naif_id = 0;
        try {
            naif_id = std::stoi(id);
        } catch (const std::exception& e) {
            std::cerr << "[ioccultcalc] Skipping invalid NAIF ID '" << id
                      << "': " << e.what() << "\n";
            continue;
        }
        bodies.add_spk_body(id, naif_id, kernel,
                            configured_body_physics(config, id));
    }
}

astrometry::OrbitingChebyshevEphemeris::PianoRiferimento orbit_plane(
    const core::IOCConfig& config, const std::string& base) {
    using Plane = astrometry::OrbitingChebyshevEphemeris::PianoRiferimento;
    const bool is_ecliptic =
        config.get<std::string>(base + ".orbit.plane", "equatorial") ==
        "ecliptic";
    return is_ecliptic ? Plane::Eclittico : Plane::Equatoriale;
}

MutualOrbit configured_mutual_orbit(const core::IOCConfig& config,
                                    const std::string& base,
                                    const KeplerianElements& primary_elements) {
    MutualOrbit orbit;
    orbit.a_km = config.get<double>(base + ".orbit.a_km", 0.0);
    orbit.e = config.get<double>(base + ".orbit.e", 0.0);
    orbit.i_deg = config.get<double>(base + ".orbit.i_deg", 0.0);
    orbit.node_deg = config.get<double>(base + ".orbit.node_deg", 0.0);
    orbit.peri_deg = config.get<double>(base + ".orbit.peri_deg", 0.0);
    orbit.M_deg = config.get<double>(base + ".orbit.M_deg", 0.0);
    orbit.period_days = config.get<double>(base + ".orbit.period_days", 0.0);
    orbit.epoch = time::EpochTDB::from_mjd(config.get<double>(
        base + ".orbit.epoch_mjd", primary_elements.epoch.mjd()));
    orbit.piano = orbit_plane(config, base);
    return orbit;
}

/// One satellite of system_bodies.<id>, around its loaded primary.
void add_configured_satellite(const core::IOCConfig& config,
                              const std::string& id, BodySet& bodies) {
    const std::string base = "system_bodies." + id;
    const std::string primary_id =
        config.get<std::string>(base + ".primary", "");
    const PreparedBody* primary = bodies.find(primary_id);
    if (primary == nullptr || !primary->elements) {
        std::cout << "[sistema] " << id << ": il primario '" << primary_id
                  << "' manca o non e' fra i corpi caricati. Corpo ignorato.\n";
        return;
    }
    try {
        const MutualOrbit orbit =
            configured_mutual_orbit(config, base, *primary->elements);
        bodies.add_satellite(id, primary_id, orbit,
                             configured_body_physics(config, id));
        std::cout << "[sistema] " << id << ": satellite di " << primary_id
                  << ", a=" << orbit.a_km << " km, P=" << orbit.period_days
                  << " d\n";
    } catch (const std::exception& e) {
        std::cout << "[sistema] " << id << ": " << e.what()
                  << ". Corpo ignorato.\n";
    }
}

}  // namespace

void add_system_bodies(const Prediction& prediction) {
    const auto& config = prediction.cli.config;
    const std::vector<std::string> naif_ids =
        parse_asteroid_list(prediction.targets.system_ids);
    add_spk_bodies(prediction.targets.system_kernel, naif_ids, config,
                   prediction.bodies);
    for (const auto& id : config.get_keys("system_bodies"))
        if (config.has("system_bodies." + id + ".orbit.a_km"))
            add_configured_satellite(config, id, prediction.bodies);
}

}  // namespace ioccultcalc

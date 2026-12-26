#include <algorithm>
#include <iostream>
#include <span>

#include "AsteroidElementTables.hpp"
#include "astdyn/ephemeris/AsteroidPerturbations.hpp"
#include "astdyn/ephemeris/De441Perturbers.hpp"

namespace astdyn::ephemeris::perturber_sets {
namespace {

using perturber_tables::AsteroidElementsRecord;

AsteroidData to_asteroid_data(const AsteroidElementsRecord& record) {
    AsteroidData asteroid;
    asteroid.number = record.number;
    asteroid.naif_id = record.naif_id;
    asteroid.name = record.name;
    asteroid.gm =
        physics::GravitationalParameter::from_km3_s2(record.gm_km3_s2);
    asteroid.a = physics::Distance::from_au(record.a_au);
    asteroid.e = record.eccentricity;
    asteroid.i = astrometry::Angle::from_deg(record.inclination_deg);
    asteroid.omega = astrometry::Angle::from_deg(record.arg_perihelion_deg);
    asteroid.Omega = astrometry::Angle::from_deg(record.node_deg);
    asteroid.M0 = astrometry::Angle::from_deg(record.mean_anomaly_deg);
    asteroid.epoch = time::EpochTDB::from_mjd(record.epoch_mjd);
    asteroid.mean_motion_deg_day = record.mean_motion_deg_day;
    return asteroid;
}

std::vector<AsteroidData> to_asteroids(
    std::span<const AsteroidElementsRecord> table) {
    std::vector<AsteroidData> asteroids;
    for (const auto& record : table)
        asteroids.push_back(to_asteroid_data(record));
    return asteroids;
}

/// A DE441 body without tabulated elements: only an SPK can place it.
AsteroidData spk_only(const de441::PerturberRecord& record) {
    AsteroidData asteroid = to_asteroid_data(
        {{record.number, record.name, record.gm_km3_s2, 0.0, 0.0, 0.0},
         0.0,
         0.0,
         0.0,
         perturber_tables::SPK_ONLY_EPOCH_MJD,
         0.0,
         record.spice_id});
    asteroid.has_analytic_elements = false;
    return asteroid;
}

/// The default-set entry of the body, with the DE441 GM; else SPK-only.
AsteroidData perturber_from(const de441::PerturberRecord& record,
                            const std::vector<AsteroidData>& with_elements) {
    const auto known = std::find_if(
        with_elements.begin(), with_elements.end(),
        [&](const AsteroidData& a) { return a.naif_id == record.spice_id; });
    if (known == with_elements.end()) return spk_only(record);
    AsteroidData asteroid = *known;
    asteroid.gm =
        physics::GravitationalParameter::from_km3_s2(record.gm_km3_s2);
    return asteroid;
}

const de441::PerturberRecord* find_record(int number) {
    const auto* end = de441::PERTURBERS + de441::PERTURBER_COUNT;
    const auto* record = std::find_if(
        de441::PERTURBERS, end, [&](const de441::PerturberRecord& r) {
            return r.number == number && number != 0;
        });
    if (record != end) return record;
    std::cerr << "[perturbatori] (" << number
              << ") non e' fra i perturbatori di DE441: ignorato" << std::endl;
    return nullptr;
}

std::vector<const de441::PerturberRecord*> chosen_records(
    int most_massive_count, const std::vector<int>& numbers) {
    std::vector<const de441::PerturberRecord*> records;
    for (int number : numbers)
        if (const auto* record = find_record(number)) records.push_back(record);
    if (!numbers.empty()) return records;
    const int count = std::clamp(most_massive_count, 0, de441::PERTURBER_COUNT);
    for (int k = 0; k < count; ++k) records.push_back(&de441::PERTURBERS[k]);
    return records;
}

}  // namespace

std::vector<AsteroidData> default_30() {
    return to_asteroids(perturber_tables::DEFAULT_30);
}

std::vector<AsteroidData> astdyn_default_set() {
    return to_asteroids(perturber_tables::ASTDYN_DEFAULT_SET);
}

std::vector<AsteroidData> de441_selection(int most_massive_count,
                                          const std::vector<int>& numbers) {
    const std::vector<AsteroidData> with_elements = astdyn_default_set();
    // Pluto: not in the DE441 asteroid list.
    std::vector<AsteroidData> selected{with_elements.front()};
    for (const auto* record : chosen_records(most_massive_count, numbers))
        selected.push_back(perturber_from(*record, with_elements));
    return selected;
}

}  // namespace astdyn::ephemeris::perturber_sets

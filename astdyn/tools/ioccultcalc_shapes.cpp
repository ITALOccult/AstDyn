/// --shape-models: the shadow of the DAMIT shapes beside the circle.

#include <cmath>
#include <iostream>

#include "ioccultcalc_constants.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

std::string rounded(double value) {
    return std::to_string(std::lround(value));
}

std::string threshold_text(const shape::PhaseReliability& phase) {
    return phase.threshold_deg
               ? "soglia " + rounded(*phase.threshold_deg)
               : std::string("nessuna soglia provata, fino a 90");
}

/// One line per model: its band, and a warning when its rotation angle is
/// too uncertain.
void announce(const std::string& asteroid_id,
              const shape::ModelReport& model) {
    const auto& shadow = model.shadow;
    std::cout << "[shape] (" << asteroid_id << ") modello DAMIT "
              << model.info.id
              << (model.is_primary() ? " (calibrato, fascia principale)"
                                     : " (non calibrato, indicativo)")
              << ": bordi a " << rounded(shadow.edges.left_km) << " e "
              << rounded(shadow.edges.right_km)
              << " km dalla linea centrale, durata massima "
              << shadow.longest.duration_s << " s\n";
    if (!model.phase.is_reliable())
        std::cerr << "[shape] ATTENZIONE: modello " << model.info.id
                  << ", errore di fase stimato "
                  << rounded(model.phase.error_deg) << " gradi ("
                  << threshold_text(model.phase)
                  << "): la sagoma puo' non valere piu' del cerchio\n";
}

std::string entry_label(const std::string& circle_label,
                        const shape::ModelReport& model) {
    return circle_label + " - DAMIT " + model.info.id +
           (model.is_primary() ? " (primary, " : " (indicative, ") +
           shape::DAMIT_LICENSE + ")";
}

}  // namespace

void add_shape_options(po::options_description& desc) {
    desc.add_options()(
        "shape-models", po::bool_switch()->default_value(false),
        "add the shadow of the DAMIT shape models (damit.cuni.cz, CC BY 4.0) "
        "to JSON, KML and maps: the band of calibrated models is the primary "
        "one, the others are indicative (key shape.models)")(
        "shape-cache", po::value<std::string>(),
        "directory of the local copy of the DAMIT models (key "
        "shape.cache_dir, default ~/.ioccultcalc/damit)");
}

RequestedShapes::RequestedShapes(const CommandLine& cli) {
    if (!option_or_config<bool>(cli, {"shape-models", "shape.models"}, false))
        return;
    const std::string directory =
        option_or_key(cli, {"shape-cache", "shape.cache_dir"});
    archive_.emplace(directory.empty() ? DEFAULT_SHAPE_CACHE : directory);
}

std::optional<ShapeBands> RequestedShapes::bands_of(const Candidate& candidate,
                                                    double diameter_km) {
    if (!archive_) return std::nullopt;
    const std::string& id = candidate.asteroid_id;
    if (!by_asteroid_.contains(id)) {
        by_asteroid_[id] = archive_->shapes_of(id);
        for (const auto& note : by_asteroid_[id].notes)
            std::cerr << "[shape] (" << id << ") " << note << "\n";
        if (by_asteroid_[id].models.empty())
            std::cerr << "[shape] (" << id << ") resta il cerchio\n";
    }
    ShapeBands bands = shape_bands(candidate, by_asteroid_[id], diameter_km);
    for (const auto& model : bands.report.models) announce(id, model);
    return bands;
}

std::vector<MapEntry> entries_with_shapes(
    const MapEntry& circle, const std::optional<ShapeBands>& bands) {
    if (!bands) return {circle};
    std::vector<MapEntry> primary;
    std::vector<MapEntry> others = {circle};
    for (std::size_t i = 0; i < bands->paths.size(); ++i) {
        const auto& model = bands->report.models[i];
        const bool is_primary = model.is_primary();
        (is_primary ? primary : others)
            .push_back({bands->paths[i], entry_label(circle.label, model),
                        is_primary ? PRIMARY_SHAPE_COLOR
                                   : INDICATIVE_SHAPE_COLOR});
    }
    if (!primary.empty()) others.front().label += " - circle (reference)";
    primary.insert(primary.end(), others.begin(), others.end());
    return primary;
}

}  // namespace ioccultcalc

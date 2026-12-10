#include <iostream>
#include <optional>

#include "astdyn/io/NetworkPolicy.hpp"
#include "ioccultcalc_parts.hpp"

namespace ioccultcalc {
namespace {

/// Whether and from where the track uncertainty is computed.
struct UncertaintyRequest {
    std::string covariance_file;
    bool is_wanted = false;
};

/// --covariance or 'covariance'; also when the .eq1 brought covariances.
std::optional<FallbackCovariance> requested_fallback_covariance(
    const std::string& covariance_file) {
    if (covariance_file.empty()) return std::nullopt;
    auto fallback = read_covariance_file(covariance_file);
    std::cout << "[ioccultcalc] covarianza da " << covariance_file << "\n";
    return fallback;
}

void report_uncertainty(const std::vector<Candidate>& candidates) {
    for (const auto& candidate : candidates) {
        const auto& params = candidate.params;
        if (params.nonlinearity_index <= 0.0) continue;
        std::cout << "[ioccultcalc] " << candidate.asteroid_id
                  << ": ellisse 1-sigma " << params.err_major.to_arcsec()
                  << "\" x " << params.err_minor.to_arcsec() << "\" @ PA "
                  << params.err_pa.to_deg() << "   cross-track "
                  << params.cross_track_uncertainty.to_km()
                  << " km   N=" << params.nonlinearity_index << "\n";
    }
}

/// Phase 7: on by default, as in the app: an .eq1 with a covariance gives
/// no reason to write null uncertainties. physics.covariance:false turns it
/// off, except for an orbit given on the command line (--eq1,
/// --elements-dir), whose covariance is always used.
UncertaintyRequest requested_uncertainty(const Prediction& prediction) {
    const CommandLine& cli = prediction.cli;
    UncertaintyRequest request;
    request.covariance_file =
        option_or_config<std::string>(cli, {"covariance", "covariance"}, "");
    const bool is_cli_orbit =
        cli.vm.count("eq1") || cli.vm.count("elements-dir");
    request.is_wanted =
        !request.covariance_file.empty() ||
        ((cli.config.get<bool>("physics.covariance", true) || is_cli_orbit) &&
         prediction.bodies.has_any_covariance());
    return request;
}

}  // namespace

void apply_requested_uncertainty(const Prediction& prediction,
                                 std::vector<Candidate>& candidates) {
    const UncertaintyRequest request = requested_uncertainty(prediction);
    if (!request.is_wanted && !candidates.empty())
        std::cerr << "[ioccultcalc] Attenzione: nessuna covarianza dell'orbita "
                     "(ne' --covariance ne' .eq1 "
                     "con covarianza): le incertezze della traccia saranno "
                     "scritte a zero.\n";
    if (!request.is_wanted || candidates.empty()) return;
    try {
        apply_uncertainty(
            candidates, prediction.bodies,
            requested_fallback_covariance(request.covariance_file),
            prediction.session.engine());
        report_uncertainty(candidates);
    } catch (const io::OfflineModeError&) {
        throw;
    } catch (const std::exception& e) {
        std::cerr << "[ioccultcalc] Warning: covariance application failed ("
                  << e.what() << "). Results will have no uncertainty.\n";
    }
}

}  // namespace ioccultcalc

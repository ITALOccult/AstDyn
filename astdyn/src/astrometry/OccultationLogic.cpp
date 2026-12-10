/**
 * @file OccultationLogic.cpp
 * @brief OccultationLogic entry points that forward to their implementation,
 *        and the HG magnitude.
 */
#include "astdyn/astrometry/OccultationLogic.hpp"
#include "astdyn/astrometry/OccultationLogicConstants.hpp"

#include "OccultationBodySearch.hpp"
#include "OccultationSky.hpp"

#include <cmath>

namespace astdyn::astrometry {

namespace {

/// (1-G) Phi1 + G Phi2, with Phi_i = exp(-A_i tan(alpha/2)^B_i).
double phase_function(double g, double tan_half_alpha) {
    const double phi1 = std::exp(-occultation::HG_A1 *
                                 std::pow(tan_half_alpha, occultation::HG_B1));
    const double phi2 = std::exp(-occultation::HG_A2 *
                                 std::pow(tan_half_alpha, occultation::HG_B2));
    return (1.0 - g) * phi1 + g * phi2;
}

}  // namespace

double hg_magnitude(const HgParameters& hg, const ObjectDistances& distances,
                    Angle alpha) {
    const double r_au = distances.r_au, d_au = distances.d_au;
    if (hg.h_mag <= 0.0 || r_au <= 0.0 || d_au <= 0.0)
        return occultation::UNKNOWN_MAGNITUDE;
    const double t = std::tan(alpha.to_rad() / 2.0);
    if (t < 0.0) return occultation::UNKNOWN_MAGNITUDE;
    const double f = phase_function(hg.g, t);
    if (f <= 0.0) return occultation::UNKNOWN_MAGNITUDE;
    return hg.h_mag +
           occultation::DISTANCE_MODULUS_FACTOR * std::log10(r_au * d_au) -
           occultation::POGSON_RATIO * std::log10(f);
}

OccultationParameters OccultationLogic::compute_parameters(
    const EventDirections& event, const time::EpochTDB& t_ca,
    std::shared_ptr<astdyn::ephemeris::PlanetaryEphemeris> ephem) {
    return occultation::event_parameters(event, t_ca, ephem.get());
}

std::vector<OccultationSystemCandidate>
OccultationLogic::find_system_occultations(const SpkSystemSearch& search,
                                           AstDynEngine& engine) {
    return occultation::search_system(search, engine);
}

std::vector<OccultationCandidate>
OccultationLogic::find_multi_asteroid_occultations(
    const ManagedBodiesSearch& search, AstDynEngine& engine) {
    return occultation::search_managed_bodies(search, engine);
}

}  // namespace astdyn::astrometry

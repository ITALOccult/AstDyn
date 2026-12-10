#include "astdyn/orbit_determination/ODSmartPolicy.hpp"

#include <algorithm>
#include <utility>

#include "ODSmartPolicyConstants.hpp"
#include "ODSmartPolicyRules.hpp"
#include "astdyn/core/Dimensions.hpp"

namespace astdyn::orbit_determination {

namespace {

using namespace od_policy;
using State = physics::CartesianStateTyped<core::GCRF>;
using Observations = std::vector<observations::OpticalObservation>;

/// Heliocentric position and velocity [AU, AU/d] with the orbit's energy.
struct HeliocentricMotion {
    Eigen::Vector3d r_vec;
    Eigen::Vector3d v_vec;
    double mu_au3_d2 = 0.0;
    double r_au = 0.0;
    double v2_au2_d2 = 0.0;
    double energy_au2_d2 = 0.0;
};

HeliocentricMotion motion_of(const State& state) {
    const Eigen::Matrix<double, STATE_SIZE, 1> y = state.to_eigen_au_aud();
    HeliocentricMotion m;
    m.r_vec = y.head<SPACE_DIMENSIONS>();
    m.v_vec = y.segment<SPACE_DIMENSIONS>(SPACE_DIMENSIONS);
    m.mu_au3_d2 = state.gm.to_au3_d2();
    m.r_au = m.r_vec.norm();
    m.v2_au2_d2 = m.v_vec.squaredNorm();
    m.energy_au2_d2 = m.v2_au2_d2 / 2.0 - m.mu_au3_d2 / m.r_au;
    return m;
}

bool is_unbound(const HeliocentricMotion& m) {
    return m.energy_au2_d2 >= -UNBOUND_ENERGY_TOLERANCE;
}

double semi_major_axis_au(const HeliocentricMotion& m) {
    return -m.mu_au3_d2 / (2.0 * m.energy_au2_d2);
}

KeplerianElements unbound_elements() {
    KeplerianElements el;
    el.e = 1.0;
    el.a_au = UNBOUND_SMA_AU;
    el.is_comet = true;
    return el;
}

double inclination_deg(const HeliocentricMotion& m) {
    const Eigen::Vector3d h_vec = m.r_vec.cross(m.v_vec);
    return std::acos(std::clamp(h_vec.z() / h_vec.norm(), -1.0, 1.0)) *
           DEGREES_PER_HALF_TURN / M_PI;
}

KeplerianElements bound_elements(const HeliocentricMotion& m) {
    KeplerianElements el;
    el.a_au = semi_major_axis_au(m);
    const double rdotv = m.r_vec.dot(m.v_vec);
    const Eigen::Vector3d ecc_vec =
        (m.v2_au2_d2 / m.mu_au3_d2 - 1.0 / m.r_au) * m.r_vec -
        (rdotv / m.mu_au3_d2) * m.v_vec;
    el.e = ecc_vec.norm();
    el.q_au = el.a_au * (1.0 - el.e);
    el.Q_au = el.a_au * (1.0 + el.e);
    el.i_deg = inclination_deg(m);
    el.is_neo = (el.q_au < NEO_MAX_Q_AU);
    el.is_mba = (el.a_au > MBA_MIN_A_AU && el.a_au < MBA_MAX_A_AU);
    el.is_comet = (el.e >= 1.0 || el.q_au < COMET_MAX_Q_AU);
    return el;
}

std::pair<double, double> mjd_span(const Observations& obs) {
    double t_min = obs.front().time.mjd();
    double t_max = obs.front().time.mjd();
    for (const auto& o : obs) {
        t_min = std::min(t_min, o.time.mjd());
        t_max = std::max(t_max, o.time.mjd());
    }
    return {t_min, t_max};
}

/// Why the arc cannot support an unconstrained fit; empty when it can.
std::string rejection_reason_of(const ArcInfo& info) {
    if (info.n_obs < MIN_OBSERVATIONS_FOR_FIT)
        return "N_obs=" + std::to_string(info.n_obs) + " < 10";
    if (info.arc_days < MIN_ARC_DAYS)
        return "arc=" + std::to_string(static_cast<int>(info.arc_days)) +
               " days < 60";
    return {};
}

const char* orbital_class_name(const KeplerianElements& el) {
    if (el.is_neo) return "NEO";
    if (el.is_mba) return "MBA";
    return el.is_comet ? "COMET" : "OTHER";
}

}  // namespace

void ODPolicyAnalysis::print() const {
    std::cout << "[ODSmartPolicy] Orbital class: "
              << orbital_class_name(elements) << "  a=" << elements.a_au
              << " AU" << "  q=" << elements.q_au << " AU"
              << "  e=" << elements.e << "\n";
    std::cout << "[ODSmartPolicy] Arc: " << arc.n_obs << " obs, "
              << arc.arc_days << " days ("
              << (arc.is_admissible ? "ADMISSIBLE"
                                    : "INADMISSIBLE: " + arc.rejection_reason)
              << ")\n";
    std::cout << "[ODSmartPolicy] Force model: " << force.rationale << "\n";
}

KeplerianElements ODPolicyEngine::compute_keplerian(const State& state) {
    const HeliocentricMotion m = motion_of(state);
    // Parabolic / hyperbolic safeguard
    if (is_unbound(m)) return unbound_elements();
    return bound_elements(m);
}

double ODPolicyEngine::compute_sma_au(const State& state) {
    const HeliocentricMotion m = motion_of(state);
    if (is_unbound(m)) return UNBOUND_SMA_AU;
    return semi_major_axis_au(m);
}

ArcInfo ODPolicyEngine::analyze_arc(const Observations& obs) {
    ArcInfo info;
    info.n_obs = static_cast<int>(obs.size());
    if (info.n_obs < MIN_OBSERVATIONS_FOR_ARC) {
        info.is_admissible = false;
        info.rejection_reason = "fewer than 2 observations";
        return info;
    }
    const auto [t_min, t_max] = mjd_span(obs);
    info.arc_days = t_max - t_min;
    info.arc_years = info.arc_days / DAYS_PER_JULIAN_YEAR;
    info.rejection_reason = rejection_reason_of(info);
    info.is_admissible = info.rejection_reason.empty();
    return info;
}

ForceModelPolicy ODPolicyEngine::select_force_model(
    const KeplerianElements& el, const ArcInfo& arc,
    const propagation::PropagatorSettings& base) {
    ForceModelPolicy p;
    p.use_relativity = base.include_relativity || needs_relativity(el);
    p.fit_yarkovsky = should_fit_yarkovsky(el, arc);
    p.use_reduced_step = may_approach_earth(el);
    p.suggested_step_days = suggested_step_days(el);
    p.rationale = rationale_of(el, arc);
    return p;
}

ODPolicyAnalysis ODPolicyEngine::analyze(
    const State& iod_state, const Observations& obs,
    const propagation::PropagatorSettings& base_settings) {
    ODPolicyAnalysis result;
    result.elements = compute_keplerian(iod_state);
    result.arc = analyze_arc(obs);
    result.force =
        select_force_model(result.elements, result.arc, base_settings);
    // Patch PropagatorSettings
    result.propagator_settings = base_settings;
    result.propagator_settings.include_relativity = result.force.use_relativity;
    return result;
}

void ODPolicyEngine::apply_auto_weights(Observations& obs) {
    for (auto& o : obs) {
        // Skip if user has set a non-default sigma
        if (o.sigma_ra.to_arcsec() > DEFAULT_SIGMA_MAX_ARCSEC) continue;
        const double sigma_arcsec =
            catalog_sigma_arcsec(o.observatory_code, o.time.mjd());
        o.sigma_ra = astrometry::Angle::from_arcsec(sigma_arcsec);
        o.sigma_dec = astrometry::Angle::from_arcsec(sigma_arcsec);
    }
}

}  // namespace astdyn::orbit_determination

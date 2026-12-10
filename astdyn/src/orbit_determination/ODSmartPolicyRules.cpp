#include "ODSmartPolicyRules.hpp"

#include <algorithm>

#include "ODSmartPolicyConstants.hpp"

namespace astdyn::orbit_determination::od_policy {

bool needs_relativity(const KeplerianElements& el) {
    return el.q_au < PPN_MAX_Q_AU;
}

bool should_fit_yarkovsky(const KeplerianElements& el, const ArcInfo& arc) {
    return el.is_neo && arc.arc_years > YARKOVSKY_MIN_ARC_YEARS;
}

bool may_approach_earth(const KeplerianElements& el) {
    return el.q_au < EARTH_BELT_OUTER_AU && el.Q_au > EARTH_BELT_INNER_AU;
}

double suggested_step_days(const KeplerianElements& el) {
    if (may_approach_earth(el)) return CLOSE_APPROACH_STEP_DAYS;
    return el.is_mba ? MBA_STEP_DAYS : DEFAULT_STEP_DAYS;
}

std::string rationale_of(const KeplerianElements& el, const ArcInfo& arc) {
    std::string log;
    if (needs_relativity(el)) log += "PPN:ON(q<0.5AU) ";
    if (should_fit_yarkovsky(el, arc)) log += "Yark:FIT(NEO+arc>10yr) ";
    if (may_approach_earth(el))
        log += "ReducedStep(MOID<0.1AU) ";
    else if (el.is_mba)
        log += "MBA:step=1d ";
    if (log.empty()) log = "default";
    return log;
}

/// Observatory-code / epoch → recommended σ [arcsec].
double catalog_sigma_arcsec(const std::string& code, double mjd) {
    if (std::ranges::find(MODERN_SURVEY_CODES, code) !=
        MODERN_SURVEY_CODES.end())
        return MODERN_SURVEY_SIGMA_ARCSEC;
    if (mjd < MJD_YEAR_2000) return PHOTOGRAPHIC_SIGMA_ARCSEC;
    return CCD_SIGMA_ARCSEC;
}

}  // namespace astdyn::orbit_determination::od_policy
